# HNSC_SetA proje devir teslimi

**Durum, 9 Aralık 2026.** Bu dosya, HNSC_SetA projesine ve sözlü provaya başka bir ajanın kaldığı yerden devam edebilmesi için hazırlandı. Son bölümde çalışan Python dosyasının tamamı bulunuyor. Kullanıcı hocaya bire bir açıklama yapacak. Ayrı bir slayt sunumu istemedi. Önceliği, kodda hangi verinin nereye girdiğini, hangi sonucun çıktığını ve bunu neden yaptığını kendi cümleleriyle anlatabilmek.

## 1. Kaldığımız yer

**Kullanıcıya sıradaki soru zaten soruldu ve henüz cevaplanmadı:** “`load_data()` içinde sayım tablosundaki sütunlarla örnek listesini neden eşleştiriyoruz? Bu eşleştirmeyi yapmazsak analizde ne yanlış gidebilir?” Yeni ajanın ilk işi bu sorudan devam etmek. Daha önceki ZIP ve dosya yolu sorusunu kullanıcı atlamak istedi. Aynı soruyu yeni kelimelerle tekrar sorma.

Prova kuralı **tek soru → kullanıcının cevabını bekle → doğru ve eksik kısmı kısaca söyle → sıradaki tek soru**. Kullanıcı bir adımı anlamadığında aradaki hesabı atlamadan aynı örnek üzerinden anlat. Kod gösterirken önce girdiyi ve çıktıyı söyle. Kullanıcı kavramları sıfırdan öğreniyor. “3 okuma” ile “3 ayrı gen” farkı, ortalama ile belirsizlik farkı ve t-skorundan p-değerine geçiş özellikle ayrıntılı konuşuldu. Aşağıdaki açıklamalar ajanın referansı. Prova sırasında bunların hepsini bir seferde kullanıcıya okutma.

**İki ayrı proje işi yapıldı.** Transkriptom analizi kullanıcı verisiyle çalıştırıldı ve çıktıları doğrulandı. DeepVarPred, MARiO ve ESMRank özgün yayınlardan incelenerek İngilizce Word raporu hazırlandı. Bu üç mutasyon etkisi algoritması HNSC_SetA üzerinde çalıştırılmadı. DESeq2, ekzom varyant analizi, mikrobiyom istatistiği ve sınıflandırma modelleri bu çalışmada çalıştırılmadı.

## 2. Dosyalar, çalıştırma ve GitHub

Yerel proje klasörü `C:/Users/burak/Documents/Projects/omics`. Kod, girdi ve teslim dosyaları deponun `main` dalında. [GitHub deposu](https://github.com/BurakTekins/omics/tree/main)

| Dosya | İşlevi ve durumu |
|---|---|
| [hnsc_transcriptomics.py](hnsc_transcriptomics.py) | Argümansız transkriptom analizi. GitHub’da ve bu raporun sonunda tam metin olarak var. |
| [HNSC_SetA.zip](HNSC_SetA.zip) | Kodun yanında duran ders verisi arşivi. |
| [requirements.txt](requirements.txt) | Analizi çalıştırmak için gereken Python paketleri. |
| [HNSC_SetA_Welch_Bonferroni.tsv](HNSC_SetA_Welch_Bonferroni.tsv) | 15.009 genin tam test sonuçları. GitHub’da var. |
| [HNSC_SetA_RNAseq_PCA.pdf](HNSC_SetA_RNAseq_PCA.pdf) | 40 örneğin PCA grafiği. GitHub’da var. |
| [HNSC_SetA_Dendrogram.pdf](HNSC_SetA_Dendrogram.pdf) | Hiyerarşik kümeleme grafiği. GitHub’da var. |
| [HNSC_SetA_Missense_Variant_Effect_Prediction.docx](HNSC_SetA_Missense_Variant_Effect_Prediction.docx) | İngilizce literatür raporunun güncel sürümü. İki düzenlenebilir tablo ve yedi kaynak bağlantısı içerir. |
| [Compt. omics Lesson.pdf](<C:/Users/burak/Desktop/Compt. omics Lesson.pdf>) | Kullanıcının masaüstündeki 49 sayfalık el yazısı ders notu. Başka ortamda gerekiyorsa ayrıca eklenmeli. |

Bu bilgisayarda proje VS Code’da klasör olarak açılıp Python dosyasının sağ üstündeki **▶ Run Python File** düğmesine basılır. Kod, ZIP’in yerini kendi dosya konumundan bulur ve üç çıktıyı `results/` klasörüne yazar. `.vscode/settings.json` Windows’ta proje içindeki `.venv` ortamını seçer. Yeni bir ortamda paketler `python -m pip install -r requirements.txt` ile, analiz de `python hnsc_transcriptomics.py` ile çalıştırılır. Test ortamı Python **3.12.16**, NumPy **2.3.5**, pandas **3.0.1**, ReportLab **4.4.9**, SciPy **1.18.1**. Proje Python’uyla argümansız çalışma doğrulandı. [VS Code çalıştırma kılavuzu](https://code.visualstudio.com/docs/python/run)

Deponun kökündeki TSV ve iki PDF teslim kopyalarıdır. Yerel `.venv/` ve kod çalıştırıldığında yeniden oluşan `results/` klasörü geliştirme ortamına aittir. Welch testi SciPy’ın `ttest_ind()` çağrısıyla yapılır. Bonferroni düzeltmesi NumPy ile tek satırda uygulanır. Manhattan uzaklığı ve ortalama bağlantı adımları Python kodunda açıkça görülebilir. Çizim ReportLab kullanır.

## 3. Proje verisinin kapsamı

HNSC, baş-boyun skuamöz hücreli karsinomu. HNSC_SetA, TCGA-HNSC temelli ders veri seti. RNA analizi **20 tümör ve 20 tümöre komşu normal doku örneğini** karşılaştırıyor. Bu **40 farklı hasta** demek. Karşılaştırma eşleştirilmemiş. Normal etiketli örnekler sağlıklı gönüllü dokusu diye anlatılmamalı. Veri setinde `-01` tümör, `-11` komşu normal örnek kodu.

- `samples.tsv` örnek kimliği, hasta ve grup bilgisini içerir. `clinical.tsv` hasta ve grup uyumunu çapraz kontrol etmek için okunur. Yaş, cinsiyet, evre gibi klinik değişkenler Welch testine dahil edilmedi.
- `rnaseq_counts.tsv` içindeki satırlar genleri, örnek sütunları ise o örnekte ilgili gene atanan ham okuma sayılarını temsil eder. `gene_type` protein kodlayan genleri seçmeye yarar. Sayımlar GDC STAR Counts kaynaklıdır. [GDC RNA-seq iş akışı](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/)
- `exome_mutations_2patients.tsv` yalnızca iki tümör hastasının GDC maskelenmiş somatik MAF kayıtlarını içerir. Sütun örnekleri `Hugo_Symbol`, `Variant_Classification`, `HGVSp_Short`, `SIFT`, `PolyPhen`, `gnomAD_AF`, `t_alt_count`, `t_depth`. `IMPACT` VEP’in sonuç kategorisidir. Bu iki hasta üzerinden HNSC popülasyonu hakkında genelleme yapılamaz. [GDC MAF alanları](https://docs.gdc.cancer.gov/Data/File_Formats/MAF_Format/)
- `microbiome_species_counts.tsv`, `microbiome_genus_counts.tsv` ve `taxonomy.tsv` ders projesinin mikrobiyom girdileri. Tür ve cins tabloları ayrı düzeylerdir. Veri sözlüğü düşük mikrobiyal biyokütle ve bazı tamamen sıfır örnekler olduğunu belirtir. Bu çalışmada bu girdiler üzerinden sonuç çıkarılmadı. [The Cancer Microbiome Atlas makalesi](https://pubmed.ncbi.nlm.nih.gov/33382980/)

## 4. Python kodunu main üzerinden anlatma

| Çağrı | Girdi → çıktı | Sözlüde vurgulanacak nokta |
|---|---|---|
| `load_data()` | ZIP → `genes`, `counts`, `groups` | Kimlikleri kontrol eder ve grup etiketlerini sayım sütunlarının sırasına getirir. Sayım sütunları `S2, S1`, örnek listesi `S1, S2` ise örnek listesi `S2, S1` olarak dizilir. Aksi hâlde yanlış örnekler tümör veya normal grubuna girebilir. |
| `median_ratio_normalize()` | Ham sayım matrisi → aynı boyutta log₂-normalize matris | Her örnek için bir ölçek faktörü. Referans için bütün örneklerde pozitif olan genler, gen başına geometrik ortalama ve örnek başına oran medyanı kullanılır. Ardından `log2(normalized_counts + 1)`. |
| `welch_bonferroni()` | Gen bilgisi, ham sayım, normalize matris ve grup etiketleri → gen bazında tablo | Ham sayımda protein kodlayan ve en az 20 örnekte en az 10 okuması olan genler seçilir. Test, seçilen genlerin log₂-normalize değerleriyle yapılır. Sonra çoklu test düzeltmesi uygulanır. |
| `ttest_ind(tumor, normal, axis=1, equal_var=False)` | İki bağımsız grubun log₂-normalize değerleri → t-skoru, serbestlik derecesi ve ham iki yönlü p-değeri | `axis=1` her gen satırını ayrı işler. `equal_var=False` Welch testini seçer. Kuyruk alanı hesabı ders için elle gösterildi. Güncel kod bunu SciPy’ya bırakır. |
| `exploratory_features()` | Gen bilgisi, ham sayım ve normalize matris → 40 örnek × 500 gen | En az bir örnekte okuması olan protein kodlayan genler arasından örnekler boyunca varyansı en yüksek 500’ü seçer. Bu seçimde grup etiketi ve Welch p-değeri kullanılmaz. `.T` ile satırlar örnek yapılır. |
| `sample_pca()` | 40 × 500 matris → 40 × 2 koordinat ve iki açıklanan varyans yüzdesi | Genleri kolon ortalamalarını çıkararak merkezler, NumPy SVD ile PC1 ve PC2 koordinatlarını elde eder. `groups` bu fonksiyona verilmez. |
| `average_linkage()` | Aynı 40 × 500 matris → birleşme listesi ve yaprak sırası | Manhattan uzaklığı her gendeki mutlak farkı toplar. Ortalama bağlantı, karşılıklı örnek çiftlerinin uzaklıklarının ortalamasını alır. Kümeleme PCA’nın iki boyutlu sonucunu kullanmaz. |
| `write_pca()` ve `write_dendrogram()` | PCA koordinatları veya küme birleşmeleri, ayrıca etiketler → iki PDF | Çizim kodunun ayrıntıları sunumda düşük öncelikli. PCA’da her nokta bir örnektir. Dendrogramda her yaprak bir örnektir ve birleşme yüksekliği uzaklığı gösterir. Grup renkleri sonradan eklenir. |

`main()` bu çağrıları sırayla yapar, kanvas çizimi için ReportLab kullanılır. İlk kalite kontrolünde **60.660 gen satırı**, **19.962 protein kodlayan gen**, **9.198 bütün örneklerde sıfır gen** ve **771 bütün örneklerde sıfır protein kodlayan gen** bulundu. Örnek başına medyan toplam gen sayımı tümörde **48.243.324**, normalde **61.105.814**. Analizde örnek çıkarılmadı.

## 5. Kullanıcıya anlatılan temel örnekler

### RNA ve okuma sayısı

DNA dizisi bir genin bilgisini taşır. RNA, o bilginin hücrede kullanılan ürünlerinden biridir. Bir doku örneğindeki RNA’ların bütünü transkriptomdur. RNA-seq ile RNA’dan gelen dizi parçalarından okumalar elde edilir ve bunlar genlere atanır. Örnekte A, A, C, A olarak dört okuma varsa **üç okuma A genine**, **bir okuma C genine** atanmıştır. Bu sayı doğrudan RNA molekülü veya farklı gen sayısı değildir. Analizimizde aynı genin farklı dokulardaki değerleri karşılaştırılır. DNA mutasyonu ile RNA ekspresyon değişimi farklı ölçümlerdir. Toplu doku RNA-seq, tek bir hücrenin ne yaptığını ya da proteinin aktivitesini doğrudan göstermez.

### Normalizasyon

Bir örneğin `1.000` okumasından `100`’ü, diğerinin `3.000` okumasından `300`’ü A genine aitse pay iki örnekte de `%10` olur. Bu, ham sayımları örnekler arası karşılaştırmanın neden yanıltıcı olabileceğini gösteren öğretici örnek. Gerçek kod toplam okumaya bölme kullanmaz, **medyan oran yöntemi** uygular. İki örnekte her genin ham sayımı ikinci örnekte tam iki kat ise, örnek ölçek faktörleri yaklaşık `0,707` ve `1,414` olur. Böylece örneğin `10` ve `20` sayımları bölme sonrasında yaklaşık `14,14` ve `14,14` olur. `+1`, sıfır sayım için logaritma alınmasını sağlar.

### Welch, standart hata, serbestlik derecesi ve p-değeri

Örnek değerler işlenmiş RNA ekspresyonu varsayılır. Normal grup her iki senaryoda `4, 5, 6`. İlk tümör grubu `12, 14, 16`, ikincisi `4, 5, 33`. İki durumda da normal ortalaması `5`, tümör ortalaması `14` ve gözlenen fark `9`. İkinci grupta `33` ortalamayı güçlü biçimde etkiler. Karşı gruba yakın duran örnekler sırf yakınlık yüzünden çıkarılmaz. Önce etiket ve kalite hatası için somut kanıt gerekir. PCA’daki yakınlığın çok genli genel benzerlik, Welch’in ise tek genli bir test olduğunu ayrıca ayır.

| Senaryo | Tümör varyansı | Farkın standart hatası | Welch t | Welch sd | İki yönlü p |
|---|---:|---:|---:|---:|---:|
| `12, 14, 16` | 4 | 1,29 | 6,97137 | 2,94118 | 0,00646 |
| `4, 5, 33` | 271 | 9,52 | 0,94519 | 2,01476 | 0,44370 |

Normal varyansı iki durumda da `1`. Ortalama etrafındaki sapmaların toplamı sıfır olduğundan üç gözlemde iki sapma serbesttir. Örnek varyansı kareli sapmalar toplamını `n − 1` ile böler. Farkın standart hatası `√(s_tümör²/n_tümör + s_normal²/n_normal)`. Welch formülü iki grubun varyans katkılarını birleştirir. Bir grup belirsizliğin çoğunu oluşturunca etkin serbestlik derecesi o grubun `n − 1` değerine yaklaşır. İlk örnekte `[(1/3 + 4/3)²] / [(1/3)²/2 + (4/3)²/2] = 50/17 ≈ 2,94`. [Welch testi ve serbestlik derecesi](https://www.itl.nist.gov/div898/handbook/eda/section3/eda353.htm)

`t`, gözlenen farkın kaç standart hata büyüklüğünde olduğunu söyler. H₀, iki grubun gerçek ortalamalarının eşit olmasıdır. Serbestlik derecesi t eğrisinin şeklini, t-skoru kuyruk alanının sınırını belirler. İlk örnekte `+6,97137` sağındaki alan yaklaşık `0,00322879`. Bu değer `7 − 6,97` gibi bir çıkarma işlemiyle bulunmaz. Kuyruk alanı sayısal olarak hesaplanır. Elle gösterilen yöntemde `x = √ν / tan(u)` dönüşümüyle `0` ile `0,24121433` arasındaki `sin(u)^(ν−1)` integrali yaklaşık `0,00513038` çıktı. Aynı fonksiyonun `0` ile `π/2` arasındaki alanının iki katı `1,58894696`. Bölünce sağ kuyruk `0,00322879`, sol kuyruğu ekleyince iki yönlü p `0,00645759`. p-değeri, H₀ ve test varsayımları altında bu kadar veya daha uç bir test sonucu görme olasılığıdır.

### Bonferroni ve gerçek sonuçlar

15.000 gerçek sıfır hipotezine ayrı ayrı `0,05` eşiği uygulanırsa ortalama 750 yanlış pozitif beklenir. Bu bir düşünce deneyidir. Gerçek veri setinde yanlış pozitif sayısını ölçmedik. Bonferroni, test ailesinde en az bir yanlış pozitif bulma olasılığını hedeflenen düzeyle sınırlamak için `min(1, ham p × 15.009)` uygular. Eşdeğer yol ham p’yi `0,05 / 15.009 ≈ 0,00000333` ile karşılaştırmaktır. İki işlemi art arda uygulama.

**15.009 gen test edildi. 892 gen düzeltilmiş 0,05 eşiğini geçti. 473’ünde tümör ortalaması daha yüksek, 419’unda daha düşük.** İşaret tümör eksi normal ortalama farkına ait. Bu kodun etki sütunu `log2(normalize sayım + 1)` grubunun ortalamaları arasındaki farktır. Doğrudan ham sayım farkı veya DESeq2 `log2FoldChange` tahmini diye sunulmamalı.

| Gen | Tümör − normal ortalama farkı | Ham p | Düzeltilmiş p |
|---|---:|---:|---:|
| QARS1 | −1,113 | 3,95 × 10⁻¹⁵ | 5,93 × 10⁻¹¹ |
| HOXD11 | +5,913 | 8,16 × 10⁻¹⁵ | 1,23 × 10⁻¹⁰ |
| KRT4 | −7,686 | 4,16 × 10⁻⁶ | 0,0624 |

KRT4, büyük görünen fark ve küçük ham p’nin çoklu testten sonra eşiği geçmeyebileceğini anlatmak için kullanıldı. Artan RNA düzeyi tek başına bir geni onkogen, azalan düzey de tek başına tümör baskılayıcı olarak sınıflandırmaya yetmez. Sonuç gözlemsel bir grup karşılaştırmasıdır.

### PCA ve dendrogram

PCA’da her nokta bir örnektir. PC1 seçilen 500 gen üzerinden değişkenliğin **%34,0**’ını, PC2 **%17,8**’ini açıklar. İkisi yaklaşık **%51,8**. Bunlar doğruluk oranı değildir. Gruplar kısmen ayrışır ve örtüşür. Manhattan örneği `A=(2,5)`, `B=(4,4)`, `C=(9,4)`. Uzaklıklar `AB=3`, `BC=5`, `AC=8`. A ve B önce birleşir. Yeni kümenin C’ye ortalama bağlantı uzaklığı `(5+8)/2=6,5` olur. Gerçek dendrogramın en üst ayrımında bir dal **3 komşu normal**, diğer dal **17 komşu normal ve 20 tümör** içerir.

“892 gen farklıyken neden kümeler temiz ayrılmadı?” sorusunun cevabı: Welch, etiketli iki grupta **her genin ortalamasını** test ediyor. Kümeleme önceden etikete bakmadan seçilmiş 500 genle **örneklerin genel benzerliğine** bakıyor. Ortalamalar farklı olsa bile hastaların tekil değerleri ve çok genli profilleri örtüşebilir. Ders notlarında s. 2–3 hipotez ve Bonferroni, s. 7–11 Manhattan uzaklığı ve bağlantı yöntemleri, s. 33–34 ve 45–48 PCA ile ilişkilidir. Ders örneğindeki Z testi mantığı anlatıldı, uygulamada iki bağımsız grubun varyansları örneklerden tahmin edildiği için Welch kullanıldı.

## 6. Üç mutasyon etkisi algoritması

Önce temel kavramlar: **missense** tek amino asit değişimidir, örneğin `p.R175H` 175. pozisyonda `R → H`. **Somatik** değişim bir hücre soyunda yaşam sırasında ortaya çıkar. **Driver** tümör davranışına katkı sağlar, **passenger** eşlik eder. **VUS** için sınıflandırmaya yeterli kanıt yoktur. Protein stabilitesi, klinik patojenite ve tümör sürücülüğü birbirinden farklı değerlendirme hedefleridir.

### DeepVarPred

**28 Kasım 2026, Human Genomics, Article in Press.** Referans DNA, alternatif DNA ve 24 yöntemin 46 skor alanını üç kanallı sayısal görüntüye kodlar. ResNet34 CNN ayrı somatik ve germline modelleriyle pozitif sınıf skoru üretir. Germline ClinVar testinde **0,965 AUROC**. Somatik model 134 eğitim dışı kanser geninde **0,840 AUROC**, karşılaştırmada CADD **0,802** ve REVEL **0,670**. COSMIC pozitif etiketleri tümörde gözlenmiş varyantlara dayanır. Deneysel sürücü doğrulaması anlamına gelmez. Ablasyon analizinde birleşik skorlar performansın ana kaynağıydı. Seçilmiş 10 `PAH` VUS’ta enzim aktivitesi azaldı ve dokuzu istatistiksel olarak anlamlıydı. HNSC_SetA için genom koordinatı ve alel, referans dizi ve uyumlu dbNSFP özellikleri gerekir. Çalışma `GRCh37/hg19` kullanır. [DeepVarPred özgün makalesi](https://link.springer.com/article/10.1186/s40246-026-01082-y)

### MARiO

**16 Kasım 2026, Cancer Science, çevrimiçi kayıt sürümü.** XGBoost beş fonksiyon tahmini (`AlphaMissense`, `VEST4`, `ESM1b`, `SIFT`, `PolyPhen-2 HVAR`) ile `PAF`, `VAF` ve düzeltilmiş `TMB`’yi birleştirir. PAF popülasyondaki alel sıklığıdır. VAF tümör örneğinde o konumdaki okumaların varyantı destekleyen oranıdır. `35/100 = %35 VAF`, ancak tümör saflığı ve kopya sayısı bu oranı etkileyebilir. TMB uygun somatik mutasyonların megabaz başına yüküdür. Model gözlenen ve kanser türü ile mutasyona uğramış genlerden beklenen `log(1 + TMB)` arasındaki farkı kullanır. MSK-IMPACT üzerinden model geliştirilirken ayrı hastane kohortunda 1.271 hasta ve 10.180 missense varyant incelendi. Ortalama **0,922 AUROC**. Aynı tek test bölmesinde MARiO **0,927**, AlphaMissense **0,887**. VUS eğitimden çıkarıldı, iç testte negatif tarafta sayıldı. Dış TCGA değerlendirmesi kesin ClinVar etiketli HNSC varyantlarını da içerdi. HNSC_SetA için MAF’ta VAF hesaplanabilir. Uyumlu gnomAD sürümü, PolyPhen-2 HVAR, diğer skorlar ve güvenilir TMB gerekir. MAF’tan tek başına güvenilir TMB çıkarılacağı garanti değildir. [MARiO özgün makalesi](https://pmc.ncbi.nlm.nih.gov/articles/PMC13774893/)

### ESMRank

**29 Ekim 2026, Molecular Systems Biology.** ESM2 modelinin protein dizisi temsillerini konum ve fizikokimyasal özelliklerle birleştirir. Deep mutational scanning deneyleri birçok amino asit değişiminin etkisini paralel ölçer. Deney sıralamalarından uzlaşı sırası üretilir ve LambdaMART aynı proteindeki varyantları göreli toleransa göre sıralamayı öğrenir. Model **1.033.002 varyantla** eğitildi. Benzerlik filtresinden sonra kalan **512 Human Domainome domeninde** medyan Spearman **0,62**, ThermoMPNN **0,46**. Özellikle katlanma, stabilite ve bollukla ilgili ölçümlerde güçlüdür. Aktivite ve bağlanma sonuçları daha değişkendir. HNSC_SetA için `HGVSp_Short` değişimi, doğru protein izoformu ve referans amino asitle eşleşmelidir. Skorun göreli sıralama anlamı vardır. [ESMRank özgün makalesi](https://link.springer.com/article/10.1038/s44320-026-00252-3)

**Sözlüde üç kısa cevap:** DeepVarPred birden çok patojenite tahminini birleştirir. MARiO hastanın tümör bağlamını ekler. ESMRank hangi amino asit değişikliklerinin proteinde daha az tolere edildiğini sıralar. AUROC bir sınıflandırıcının pozitifleri negatiflerin önüne koyma başarısını, Spearman iki sıralamanın uyuşmasını ölçer. Bu makalelerin skorlarından tek bir genel sıralama çıkarılmamalı. Yöntemlerin üçü yakın tarihli seçilmiş örneklerdir, literatürün dünyadaki kesin son üç yayını oldukları öne sürülmedi.

## 7. Prova sırası ve sınırlar

İlk bekleyen `load_data()` sorusundan sonra sırasıyla normalizasyon ve `+1`, gen filtresi, Welch ve p-değeri, Bonferroni ve KRT4, PCA ve dendrogram arasındaki fark, sonra üç algoritmanın girdisi ve çıktısı sorulabilir. “Bunlardan hangisini siz çalıştırdınız?” sorusu kapsamı kontrol eder. Kullanıcı anlatabiliyorsa sıradaki soruya geç. Zorlanırsa `4, 5, 6` örneğine dön. Çizim geometrisi, terminal argümanları veya kütüphane kurulumuyla prova süresini harcama.

Hoca DESeq2’yi sorarsa, bunu ham tam sayı sayımlarına negatif binom model uygulayan ayrı bir analiz olarak açıkla. Mevcut **892** sayısı Welch–Bonferroni çıktısı. DESeq2 çalıştırıldığı ya da sonuçların bu yöntemle doğrulandığı iddia edilmemeli. [DESeq2 kılavuzu](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)

Sözlü provada güncel kodu esas al. Kullanıcı Welch hesabının hazır fonksiyona bırakılmasını tercih etti. SciPy sürümünde önceki 15.009 genin sonuçları sayısal tolerans içinde eşleşti ve aynı 892 gen anlamlı çıktı. Bonferroni için ek bir kütüphane gerekli görülmedi. Prova sonrası kullanıcı isterse hangi sonuçların daha ileri düzey doğrulama gerektirdiğini ayrı değerlendir.

## 8. Güncel Python kodunun tamamı

```python
from collections import Counter
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas
from scipy.stats import ttest_ind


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
    # Test one gene per row without assuming equal group variances.
    test = ttest_ind(tumor, normal, axis=1, equal_var=False)
    if not np.isfinite(test.statistic).all():
        raise ValueError('A tested gene has no within-group variance.')

    # Bonferroni multiplies each raw p-value by the number of genes tested and caps it at 1.
    adjusted = np.minimum(1, test.pvalue * keep.sum())

    return pd.DataFrame({
        'gene_id': genes.index[keep],
        'gene_name': genes['gene_name'][keep].to_numpy(),
        'normal_mean_log2': normal_mean,
        'tumor_mean_log2': tumor_mean,
        'tumor_minus_normal_mean_log2': difference,
        'welch_t': test.statistic,
        'welch_df': test.df,
        'p_value': test.pvalue,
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
```
