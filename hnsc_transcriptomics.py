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
    # Read the ZIP beside this script and write the table and plots to results/.
    project_dir = Path(__file__).resolve().parent
    genes, counts, groups = load_data(project_dir / 'HNSC_SetA.zip')
    expression = median_ratio_normalize(counts)
    results = welch_bonferroni(genes, counts, expression, groups)
    features = exploratory_features(genes, counts, expression)
    scores, variance = sample_pca(features)
    merges, leaves = average_linkage(features)

    output_dir = project_dir / 'results'
    output_dir.mkdir(exist_ok=True)
    results.to_csv(output_dir / 'HNSC_SetA_Welch_Bonferroni.tsv', sep='\t', index=False,
                   float_format='%.12g')
    write_pca(output_dir / 'HNSC_SetA_RNAseq_PCA.pdf', scores, variance, groups)
    write_dendrogram(output_dir / 'HNSC_SetA_Dendrogram.pdf', merges, leaves, groups)

    print(f'Results saved to {output_dir}')


def load_data(archive_path):
    # Read counts and metadata, then align group labels to the order of the count columns.
    with ZipFile(archive_path) as archive:
        tables = []
        for filename in ('samples.tsv', 'clinical.tsv', 'rnaseq_counts.tsv'):
            with archive.open(f'HNSC_SetA/{filename}') as table_file:
                tables.append(pd.read_csv(table_file, sep='\t', dtype=str, keep_default_na=False))
    samples, clinical, genes = tables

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
    _, leaves = clusters.popitem()
    return merges, leaves


def draw_sample(canvas, x, y, group):
    # Use the same shape and color for each tissue group in both plots.
    canvas.setFillColor(HexColor(COLORS[group]))
    if group == NORMAL:
        canvas.circle(x, y, 4, stroke=0, fill=1)
    else:
        canvas.rect(x - 4, y - 4, 8, 8, stroke=0, fill=1)


def start_plot(path, title, subtitle):
    figure = Canvas(str(path), pagesize=(700, 430))
    figure.setTitle(title)
    figure.setFont('Helvetica-Bold', 20)
    figure.drawString(55, 395, title)
    figure.setFont('Helvetica', 10)
    figure.drawString(55, 373, subtitle)
    for x, group, label in [(75, NORMAL, 'Adjacent normal (20)'), (245, TUMOR, 'Tumor (20)')]:
        draw_sample(figure, x + 4, 349, group)
        figure.setFillColor(HexColor('#344759'))
        figure.drawString(x + 14, 345, label)
    return figure


def write_pca(path, scores, variance, groups):
    # Each sample contributes its PC1 and PC2 scores and its tissue label.
    figure = start_plot(path, 'HNSC_SetA RNA-seq PCA', '500 most variable protein-coding genes')
    left, bottom, width, height = 72, 68, 575, 240
    low = np.floor(scores.min(axis=0) / 25) * 25 - 25
    high = np.ceil(scores.max(axis=0) / 25) * 25 + 25
    figure.line(left, bottom, left + width, bottom)
    figure.line(left, bottom, left, bottom + height)
    for fraction in (0, 0.5, 1):
        x_value, y_value = low + fraction * (high - low)
        figure.drawCentredString(left + fraction * width, bottom - 15, f'{x_value:g}')
        figure.drawRightString(left - 7, bottom + fraction * height - 3, f'{y_value:g}')
    figure.drawCentredString(left + width / 2, 32, f'PC1 ({variance[0]:.1f}%)')
    figure.drawString(left, bottom + height + 11, f'PC2 ({variance[1]:.1f}%)')
    points = (scores - low) / (high - low) * [width, height] + [left, bottom]
    for (x, y), group in zip(points, groups):
        draw_sample(figure, x, y, group)
    figure.save()


def write_dendrogram(path, merges, leaves, groups):
    # Merge distances determine branch heights. Leaf order places the samples left to right.
    figure = start_plot(path, 'HNSC_SetA hierarchical clustering', 'Manhattan distance, average linkage')
    bottom = 68
    positions = {leaf: (80 + j * 570 / (len(leaves) - 1), bottom) for j, leaf in enumerate(leaves)}
    height_scale = 240 / merges[-1][2]
    figure.line(68, bottom, 68, bottom + 240)
    for tick in range(0, int(merges[-1][2]) + 1, 500):
        figure.drawRightString(62, bottom + height_scale * tick - 3, str(tick))

    for index, (left, right, height) in enumerate(merges, len(groups)):
        xa, ya = positions[left]
        xb, yb = positions[right]
        top = bottom + height_scale * height
        figure.lines([(xa, ya, xa, top), (xb, yb, xb, top), (xa, top, xb, top)])
        positions[index] = ((xa + xb) / 2, top)

    for index in leaves:
        x, _ = positions[index]
        draw_sample(figure, x, bottom - 8, groups[index])
    figure.save()


if __name__ == '__main__':
    main()
