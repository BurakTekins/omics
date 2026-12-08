import argparse
from collections import Counter
from itertools import combinations
from math import lgamma
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas


NORMAL = 'Normal'
TUMOR = 'Tumor'
COLORS = {NORMAL: '#116D97', TUMOR: '#B54632'}


def main():
    # Read the ZIP path and output directory, then run the analysis and write the table and plots.
    parser = argparse.ArgumentParser(description='Run the HNSC_SetA RNA-seq lesson analysis.')
    parser.add_argument('archive', type=Path, help='Path to HNSC_SetA.zip')
    parser.add_argument('output_dir', type=Path, help='Directory for the TSV and two plots')
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    genes, counts, groups = load_data(args.archive)
    print(f'Sample groups: {dict(Counter(groups))}. Gene rows: {len(genes)}.')
    print(f"Protein-coding rows: {(genes['gene_type'] == 'protein_coding').sum()}.")
    for group in (NORMAL, TUMOR):
        median_reads = np.median(counts[:, groups == group].sum(axis=0))
        print(f'{group} median total gene counts: {median_reads:.0f}.')
    expression = median_ratio_normalize(counts)
    results = welch_bonferroni(genes, counts, expression, groups)
    features = exploratory_features(genes, counts, expression)
    scores, variance = sample_pca(features)
    merges = average_linkage(features)

    results.to_csv(args.output_dir / 'HNSC_SetA_Welch_Bonferroni.tsv', sep='\t', index=False,
                   float_format='%.12g', mode='x')
    write_pca(args.output_dir / 'HNSC_SetA_RNAseq_PCA.pdf', scores, variance, groups)
    write_dendrogram(args.output_dir / 'HNSC_SetA_Dendrogram.pdf', merges, groups)

    significant = results[results['bonferroni_p'] < 0.05]
    up = int((significant['tumor_minus_normal_mean_log2'] > 0).sum())
    print(f'Tested genes: {len(results)}. Bonferroni hits: {len(significant)} (up {up}, down {len(significant) - up}).')
    print(f'PCA explained variance: PC1 {variance[0]:.1f}%, PC2 {variance[1]:.1f}%.')
    for index in merges[-1][:2]:
        leaves = leaf_order(index, merges, len(groups))
        print(f'Top-level cluster: {dict(Counter(groups[leaves]))}')


def load_data(archive_path):
    # Read counts and metadata, then align group labels to the order of the count columns.
    with ZipFile(archive_path) as archive:
        with archive.open('HNSC_SetA/samples.tsv') as sample_file:
            samples = pd.read_csv(sample_file, sep='\t', dtype=str, keep_default_na=False)
        with archive.open('HNSC_SetA/clinical.tsv') as clinical_file:
            clinical = pd.read_csv(clinical_file, sep='\t', dtype=str, keep_default_na=False)
        with archive.open('HNSC_SetA/rnaseq_counts.tsv') as counts_file:
            genes = pd.read_csv(counts_file, sep='\t', dtype=str, keep_default_na=False)

    samples = samples.set_index('sample_id')
    clinical = clinical.set_index('sample_id')
    genes = genes.set_index('gene_id')
    matrix = genes.drop(columns=['gene_name', 'gene_type'])
    if not samples.index.is_unique or not genes.index.is_unique or not matrix.columns.is_unique:
        raise ValueError('Sample and gene identifiers must be unique.')
    if set(matrix.columns) != set(samples.index):
        raise ValueError('RNA-seq columns do not match the sample metadata.')

    samples = samples.loc[matrix.columns]
    if not clinical.index.is_unique or set(clinical.index) != set(samples.index):
        raise ValueError('Clinical records do not match the sample metadata.')
    identity_fields = ['patient', 'group']
    if not clinical.loc[samples.index, identity_fields].equals(samples[identity_fields]):
        raise ValueError('Patient or group labels differ between metadata files.')
    groups = samples['group'].to_numpy()
    if Counter(groups) != {NORMAL: 20, TUMOR: 20} or not samples['patient'].is_unique:
        raise ValueError('Expected 20 samples in each group and 40 distinct patients.')
    if not np.all(matrix.map(lambda value: value.isascii() and value.isdecimal()).to_numpy()):
        raise ValueError('RNA-seq counts must be nonnegative integers.')
    return genes, matrix.to_numpy(dtype=np.int64), groups


def median_ratio_normalize(counts):
    # Estimate one size factor per sample from genes with positive counts in every sample.
    # Return log2-transformed normalized counts for the tests and plots.
    reference_genes = counts[(counts > 0).all(axis=1)]
    if len(reference_genes) == 0:
        raise ValueError('No genes have positive counts in every sample.')
    geometric_means = np.exp(np.log(reference_genes).mean(axis=1))
    ratios = reference_genes / geometric_means[:, None]
    size_factors = np.median(ratios, axis=0)
    normalized_counts = counts / size_factors
    return np.log2(normalized_counts + 1)


def two_sided_t_pvalues(t_values, degrees_of_freedom):
    # Integrate the upper t-distribution tail numerically, then double it for a two-sided test.
    nodes, weights = np.polynomial.legendre.leggauss(48)
    lower_angle = np.arctan(np.abs(t_values) / np.sqrt(degrees_of_freedom))
    half_width = (np.pi / 2 - lower_angle) / 2
    angles = lower_angle[:, None] + half_width[:, None] * (nodes + 1)
    density_scale = np.exp([
        lgamma((df + 1) / 2) - lgamma(df / 2) for df in degrees_of_freedom
    ]) / np.sqrt(np.pi)
    integrand = np.cos(angles) ** (degrees_of_freedom[:, None] - 1)
    weighted_area = integrand @ weights
    p_values = 2 * density_scale * half_width * weighted_area
    return np.minimum(1, p_values)


def welch_bonferroni(genes, counts, expression, groups):
    # Keep protein-coding genes with at least 10 raw reads in at least 20 samples across both groups.
    protein_coding = genes['gene_type'].to_numpy() == 'protein_coding'
    samples_with_enough_reads = (counts >= 10).sum(axis=1)
    keep = protein_coding & (samples_with_enough_reads >= 20)
    tested_expression = expression[keep]
    normal = tested_expression[:, groups == NORMAL]
    tumor = tested_expression[:, groups == TUMOR]

    normal_mean = normal.mean(axis=1)
    tumor_mean = tumor.mean(axis=1)
    # A positive difference means higher average log2 expression in tumor samples.
    difference = tumor_mean - normal_mean
    normal_count = normal.shape[1]
    tumor_count = tumor.shape[1]
    normal_mean_variance = normal.var(axis=1, ddof=1) / normal_count
    tumor_mean_variance = tumor.var(axis=1, ddof=1) / tumor_count
    difference_variance = normal_mean_variance + tumor_mean_variance
    if np.any(difference_variance <= 0):
        raise ValueError('A tested gene has no within-group variance.')

    standard_error = np.sqrt(difference_variance)
    t_values = difference / standard_error
    degrees_of_freedom = difference_variance ** 2 / (
        normal_mean_variance ** 2 / (normal_count - 1)
        + tumor_mean_variance ** 2 / (tumor_count - 1)
    )
    p_values = two_sided_t_pvalues(t_values, degrees_of_freedom)
    # Bonferroni multiplies each raw p-value by the number of genes tested and caps it at 1.
    adjusted = np.minimum(1, p_values * keep.sum())

    return pd.DataFrame({
        'gene_id': genes.index[keep],
        'gene_name': genes['gene_name'][keep].to_numpy(),
        'normal_mean_log2': normal_mean,
        'tumor_mean_log2': tumor_mean,
        'tumor_minus_normal_mean_log2': difference,
        'welch_t': t_values,
        'welch_df': degrees_of_freedom,
        'p_value': p_values,
        'bonferroni_p': adjusted,
    }).sort_values(['p_value', 'gene_id'])


def exploratory_features(genes, counts, expression):
    # Select the 500 most variable expressed protein-coding genes without using group labels.
    # Transpose so each row is a sample and each column is a gene.
    protein_coding = genes['gene_type'].to_numpy() == 'protein_coding'
    expressed = (counts > 0).any(axis=1)
    eligible = expression[protein_coding & expressed]
    gene_variance = eligible.var(axis=1, ddof=1)
    most_variable = np.argsort(gene_variance)[-500:]
    return eligible[most_variable].T


def sample_pca(features):
    # Center each gene, then use SVD to get two coordinates per sample and their explained variance.
    centered = features - features.mean(axis=0)
    left_vectors, singular_values, _ = np.linalg.svd(centered, full_matrices=False)
    scores = left_vectors[:, :2] * singular_values[:2]
    variance = 100 * singular_values[:2] ** 2 / sum(singular_values ** 2)
    return scores, variance


def average_linkage(features):
    # Manhattan distance sums absolute expression differences across the selected genes.
    # Merge the clusters with the smallest mean distance across their sample pairs.
    distances = np.abs(features[:, None, :] - features[None, :, :]).sum(axis=2)
    sample_count = len(features)
    clusters = {i: [i] for i in range(sample_count)}
    merges = []
    while len(clusters) > 1:
        candidates = []
        for left, right in combinations(clusters, 2):
            pair_distances = distances[np.ix_(clusters[left], clusters[right])]
            candidates.append((pair_distances.mean(), left, right))

        height, left, right = min(candidates)
        merged_samples = clusters.pop(left) + clusters.pop(right)
        clusters[sample_count + len(merges)] = merged_samples
        merges.append((left, right, height))
    return merges


def leaf_order(node, merges, sample_count):
    # Follow the branches to recover the original samples beneath this node.
    if node < sample_count:
        return [node]
    left, right, _ = merges[node - sample_count]
    return leaf_order(left, merges, sample_count) + leaf_order(right, merges, sample_count)


def draw_group_key(canvas, y):
    # Use the same sample colors and shapes in both plots.
    for x, group, label in [(75, NORMAL, 'Adjacent normal (20)'), (245, TUMOR, 'Tumor (20)')]:
        canvas.setFillColor(HexColor(COLORS[group]))
        if group == NORMAL:
            canvas.circle(x + 4, y + 4, 4, stroke=0, fill=1)
        else:
            canvas.rect(x, y, 8, 8, stroke=0, fill=1)
        canvas.setFillColor(HexColor('#344759'))
        canvas.setFont('Helvetica', 11)
        canvas.drawString(x + 14, y, label)


def write_pca(path, scores, variance, groups):
    # Plot one point per sample and add the tissue labels after PCA has been computed.
    with path.open('xb') as stream:
        figure = Canvas(stream, pagesize=(720, 490))
        figure.setTitle('HNSC_SetA RNA-seq PCA')
        figure.setFont('Helvetica-Bold', 21)
        figure.drawString(55, 445, 'HNSC_SetA RNA-seq PCA')
        draw_group_key(figure, 402)

        left, bottom, width, height = 80, 92, 590, 285
        minima = (np.floor(scores.min(axis=0) / 25) - 1) * 25
        maxima = (np.ceil(scores.max(axis=0) / 25) + 1) * 25
        figure.setFont('Helvetica', 10)
        for value in np.arange(minima[0], maxima[0] + 1, 25):
            x = left + (value - minima[0]) / (maxima[0] - minima[0]) * width
            figure.setStrokeColor(HexColor('#DCE5EC'))
            figure.line(x, bottom, x, bottom + height)
            figure.drawCentredString(x, bottom - 16, str(int(value)))
        for value in np.arange(minima[1], maxima[1] + 1, 25):
            y = bottom + (value - minima[1]) / (maxima[1] - minima[1]) * height
            figure.line(left, y, left + width, y)
            figure.drawRightString(left - 8, y - 3, str(int(value)))

        points = (scores - minima) / (maxima - minima) * [width, height] + [left, bottom]
        for (x, y), group in zip(points, groups):
            figure.setFillColor(HexColor(COLORS[group]))
            if group == NORMAL:
                figure.circle(x, y, 4.5, fill=1, stroke=0)
            else:
                figure.rect(x - 4, y - 4, 8, 8, fill=1, stroke=0)

        figure.setFillColor(HexColor('#344759'))
        figure.setFont('Helvetica-Bold', 12)
        figure.drawCentredString(left + width / 2, 49, f'PC1 ({variance[0]:.1f}%)')
        figure.saveState()
        figure.translate(32, bottom + height / 2)
        figure.rotate(90)
        figure.drawCentredString(0, 0, f'PC2 ({variance[1]:.1f}%)')
        figure.restoreState()
        figure.setFont('Helvetica', 10)
        figure.drawString(55, 23, '500 most variable protein-coding genes. Labels added after PCA.')
        figure.save()


def write_dendrogram(path, merges, groups):
    # Draw each merge at its linkage distance and mark the tissue group at each leaf.
    with path.open('xb') as stream:
        figure = Canvas(stream, pagesize=(740, 430))
        figure.setTitle('HNSC_SetA hierarchical clustering')
        figure.setFont('Helvetica-Bold', 21)
        figure.drawString(45, 393, 'HNSC_SetA hierarchical clustering')
        figure.setFont('Helvetica', 11)
        figure.drawString(45, 369, 'Manhattan distance, average linkage, 500 most variable protein-coding genes')

        n = len(groups)
        leaves = leaf_order(2 * n - 2, merges, n)
        positions = {index: (74 + j * 15.6, 74) for j, index in enumerate(leaves)}
        height_scale = 268 / merges[-1][2]
        figure.setFont('Helvetica', 9)
        for tick in range(0, int(merges[-1][2]) + 1, 400):
            y = 74 + height_scale * tick
            figure.setStrokeColor(HexColor('#DCE5EC'))
            figure.line(65, y, 695, y)
            figure.drawRightString(60, y - 3, str(tick))

        figure.setStrokeColor(HexColor('#344759'))
        for index, (left, right, height) in enumerate(merges, n):
            xa, ya = positions[left]
            xb, yb = positions[right]
            top = 74 + height_scale * height
            figure.lines([(xa, ya, xa, top), (xb, yb, xb, top), (xa, top, xb, top)])
            positions[index] = ((xa + xb) / 2, top)

        for index in leaves:
            x, _ = positions[index]
            group = groups[index]
            figure.setFillColor(HexColor(COLORS[group]))
            if group == NORMAL:
                figure.circle(x, 65, 4, fill=1, stroke=0)
            else:
                figure.rect(x - 4, 61, 8, 8, fill=1, stroke=0)
        draw_group_key(figure, 37)
        figure.drawString(55, 17, 'One leaf per sample. Group labels were added after clustering.')
        figure.save()


if __name__ == '__main__':
    main()
