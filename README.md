# pinn-geoid-colorado

GEO4902E tasarım projesi: Colorado 1 cm jeoit deneyi bölgesinde (35–40° K, 250–258° D) fizik bilgili sinir ağı
(PINN) ile bölgesel jeoit modeli. Depoda iki 1′ jeoit yüksekliği (N) ızgarası vardır:

| Izgara | İçerik | Düzey |
|---|---|---|
| [`LocalPINN_N_1arcmin.isg`](results/geoid/LocalPINN_N_1arcmin.isg) | yerel PINN, 5 seed ortalaması (tezin ana sonucu) | IHRS, W₀ = 62 636 853,4 m²/s² |
| [`PINN_N_1arcmin.isg`](results/geoid/PINN_N_1arcmin.isg) | tek ağlı PINN, seed 0 (aşağıdaki tek ağ karşılaştırmaları) | GRS80, W₀ = U₀ (IHRS için +0,760 m) |

Yerel PINN ızgarasının yanında iki dosya daha vardır:
[`LocalPINN_zeta_1arcmin.isg`](results/geoid/LocalPINN_zeta_1arcmin.isg) (arazi yüzeyinde yükseklik anomalisi, W₀'a göre) ve
[`LocalPINN_grids_1arcmin.csv.gz`](results/geoid/LocalPINN_grids_1arcmin.csv.gz) (basit Bouguer anomalisi, tohumlar arası
saçılma ve CGS/NGS ızgaralarından fark). H yüksekliğindeki bir nokta için N = ζ + (Δg_B/γ)·H. Son iki sütun modelin nerede
daha az güvenilir olduğunu gösterir; kalibre edilmiş bir belirsizlik değildir.

Aşağıdaki harita tek ağlı PINN ızgarasınındır.

![Tek ağlı PINN jeoit modeli](results/geoid/N_haritasi.png)

**İçindekiler:** [Amaç](#amaç) · [Sonuçlar](#sonuçlar) · [Yöntem](#yöntem) · [Veri](#veri) · [Klasör yapısı](#klasör-yapısı) ·
[Kurulum](#kurulum) · [Adım adım çalıştırma](#adım-adım-çalıştırma) · [Doğrulama kuralları](#doğrulama-kuralları) ·
[Sınırlılıklar](#sınırlılıklar)

## Amaç

Soru şu: Laplace denklemiyle kısıtlanmış bir sinir ağı, aynı ağın Laplace kısıtsız haline ve klasik jeoit modellerine
göre ne kadar doğru ve karasal veri seyrekleştiğinde ne kadar dayanıklı?

| Kısaltma | Anlamı |
|---|---|
| Yerel PINN | Küçük, örtüşen yerel ağlardan oluşan PINN (sonlu tabanlı PINN). Tezin ana sonucu |
| PINN | Gravite verisi + Laplace kaybı ile eğitilen tek ağ |
| DDN | Aynı ağ, Laplace ağırlığı 0. Başka hiçbir fark yok (yerel ağ için: yerel DDN) |
| Ağsız taban | Referans model + arazi etkisi (RTM), ağ yok |
| Klasik modeller | ITU LSMSA, ITU LSMHA, CGS, NGS (Colorado deneyinde yayımlanmış ızgaralar) |

Bütün modeller GSVS17 doğrulama hattının 222 istasyonunda jeoit yüksekliği N = h − H ile karşılaştırılır.

## Sonuçlar

Ölçü: GSVS17'de jeoit yüksekliği (N) farklarının ortalaması çıkarılmış standart sapması, cm. Küçük olan iyi.

### Ana karşılaştırma

İki sütun iki farklı hesaplama yoludur. **İstasyonda:** modelin yükseklik anomalisine istasyonun kendi ölçülen
gravitesi ve yüksekliğiyle bulunan N − ζ terimi eklenir (yayımlanmış modellerde Q ızgarası + aynı terim).
**Jeoit ızgarası:** her modelin kendi N ızgarası istasyonlara enterpole edilir (İTÜ ızgaraları 2′, diğerleri 1′).

| Model | İstasyonda | Kendi jeoit ızgarası |
|---|---|---|
| CGS | 1,75 | 1,97 |
| NGS | 2,47 | 2,72 |
| ITU LSMHA | 2,94 | 3,31 |
| ITU LSMSA | 3,05 | 3,52 |
| Ağsız taban (EIGEN-6C4 + RTM) | 2,20 | 2,48 |
| Klasik nokta kütle (ayrılmış graviteyle ayarlı) | 2,19 | – |
| **Yerel PINN**, tüm gravite verisi, 5 seed | **1,65** (1,57 ile 1,69) | 2,03 (5 seed ortalaması) |
| Yerel DDN, 5 seed | 1,76 | – |
| PINN (tek ağ), tüm gravite verisi, 10 seed | 2,20 ± 0,02 | 2,63 (seed 0; 2′ düğümlerde 3,05) |
| DDN (tek ağ), tüm gravite verisi, 10 seed | 2,44 ± 0,14 | – |

**Okuma:**

- **Yerel PINN ağsız tabanı geçiyor:** fark −0,55 cm (50 km blok bootstrap, %95 güven aralığı −0,83 ile −0,35).
  Ayarlı klasik çözümden farkı (−0,53 cm; −1,12 ile +0,19) ve CGS'den farkı anlamlı değildir.
- **Bu kazanç arazi modeline bağlıdır.** RTM referans yüzeyi derece 2190'da keskin kesilirse ağsız çözüm 2,12 cm'ye
  iner ve yerel PINN GSVS17'de ek kazanç vermez. Derece 1080'de aynı keskin kesmeyle (yaklaşık 37 km) ağsız çözüm
  2,59, yerel PINN 2,84 cm'dir; fark anlamlı değildir (+0,25 cm; −0,50 ile +0,50).
- GPS/nivelman noktalarında ayarlı klasik çözüm yerel PINN'den düşük değer verir (640 noktada 8,55'e karşı 8,82 cm).
- Aşağıdaki maddeler **tek ağlı** PINN içindir.
- **Tek ağ, ağsız tabandan ayrışmıyor.** PINN'in tabana göre kazancı yok (2,20'ye karşı 2,20). Blok-bootstrap ile
  PINN − taban farkı 0,00 cm (50 km blok, %95 güven aralığı −0,12 ile +0,10).
- PINN, DDN'den tutarlı biçimde iyi: GPU koşularında 10 seed'in 10'unda (ortalama fark 0,24 cm, p < 0,001), CPU
  tekrarında 10'da 9. Fark, GSVS17'nin kendi doğruluğuna (1,2–1,5 cm) göre küçüktür.
- PINN'in tabana eklediği düzeltme küçüktür (istasyonlarda STD yaklaşık 0,35 cm) ve taban artığını azaltmaz.
- Tek ağlı çalışmada en büyük iyileşme ağdan değil referans modelden geldi: ağsız taban xGEOID17RefB ile 2,93, EIGEN-6C4 ile 2,33 cm;
  RTM düzeltmesi bunu 2,20 cm'ye indirdi.
- Izgara değerleri istasyon değerlerinden kötüdür: düğümdeki arazi modeli yüksekliği istasyon yüksekliğinden
  farklıdır ve N − ζ terimi 100 m yükseklik farkında yaklaşık 2,5–3 cm değişir.
  İTÜ ızgaraları daha seyrek olduğundan ızgara karşılaştırması bizim lehimizedir: aynı 2′ düğümlerde PINN 3,05 cm.
- DDN'in tek tek seed sonuçları donanıma duyarlıdır (seed 0: GPU'da 2,49, CPU'da 2,68); PINN'inki değil.

PINN ızgarasının yayımlanmış jeoit ızgaralarından farkının STD'si (ortalama çıkarılmış, ortak alan): CGS 4,44, NGS 3,53,
ITU LSMHA 4,32, ITU LSMSA 4,28 cm ([harita](results/geoid/N_fark_haritasi.png),
[tablo](results/geoid/izgara_farklari_N.csv)).

### Seyrek veri

Bu bölüm ve sonraki iki bölüm tek ağlı PINN içindir.

Yalnız karasal gravite seyreltilir, havadan veri tam kalır. 5 seed, uzamsal blok doğrulaması ve erken durdurma.

| Karasal nokta | PINN | DDN | PINN'in daha iyi olduğu seed |
|---|---|---|---|
| 500 | 2,30 ± 0,19 | 3,40 ± 0,87 | 4/5 |
| 1000 | 2,27 ± 0,10 | 3,23 ± 0,64 | 5/5 |
| 2000 | 2,20 ± 0,05 | 2,90 ± 0,70 | 5/5 |
| 4000 | 2,18 ± 0,05 | 2,90 ± 0,77 | 4/5 |

PINN taban düzeyinde kalıyor, DDN dağılıyor. Bu, PINN'in seyrek veriden yeni bilgi çıkardığı anlamına gelmez: ağ
zaten tabanın üstüne az şey ekliyor.

Yerel PINN, tüm hava verisi ve 500 karasal noktayla (5 tohum, protokol `outputs/sparse_local/PROTOCOL.md`): PINN 1,99,
DDN 2,02 cm; PINN beş tohumun beşinde düşük, ama ortalama fark anlamlı değil (−0,03 cm, −0,10 ile +0,03).

### Ablasyonlar ve mekânsal blok testi

- **Laplace ağırlığı** (1000 nokta): w_L = 0 → 3,23; 10 → 2,24; 100 → 2,45; 1000 → 2,27; 10000 → 2,19. Yalnız ablasyon
  için koşuldu, ayar seçmek için kullanılmadı.
- **T ön bilgisi:** PINN, Laplace teriminin yanında bozucu potansiyele zayıf bir ön bilgi (w_T = 1) kullanır. Kaldırılırsa
  1000 noktada 2,27 yerine **8,02 cm** çıkar.
- **DDN için başka düzenlileştiriciler** (1000 nokta, 3 seed): ağırlık azaltma 1 → 3,15; 10 → 3,47; küçük ağ → 3,17
  (düz DDN 3,33, PINN 2,27). Gradyan cezası ise farkın büyük kısmını kapatır: 5 seed'de cezalı DDN 2,55, cezasız 3,18 cm
  ([Sınırlılıklar](#sınırlılıklar)). Dropout denenmedi.
- **Blok dışarıda bırakma:** bir boylam bandındaki bütün gravite verisi çıkarılınca, bant içindeki istasyonlarda PINN
  tabana yakın kalır (1,55 / 2,17 / 2,06; taban 1,59 / 2,10 / 1,97), DDN daha çok bozulur (2,15 / 2,34 / 1,96).

### Olumsuz çıkan denemeler

| Deneme | GSVS17 STD (cm) |
|---|---|
| GPS/nivelman satırlarını eğitime eklemek (PINN / DDN) | 2,76 / 3,15: tabandan kötü |
| Sentetik etiketle yoğunlaştırma (referans 1080 derece, PINN / DDN) | 4,6–5,0 / 8,0–9,3 |
| Havadan veriden nokta kütle düzeltmesi | 2,50 |
| Harmonik (nokta kütle) çözüm, EIGEN-6C4 2190 (güncel arazi terimiyle; taban 2,20) | 2,42 |
| CGS benzeri klasik zincir (düzlemsel Stokes) | 2,18: tabandan belirgin farkı yok |
| Gravite artığı üstünde SVR / GBM / GPR | 2,71 / 2,12 / 3,57 |
| GPS/nivelman artığı üstünde SVR / GBM / GPR | 3,20 / 1,97 / 4,11 |

GPS/nivelman satırlarındaki 1,97 cm, PINN ve DDN ile aynı veriyi kullanmaz (geometrik veri ekler), bu yüzden
karşılaştırılamaz.

Sayıların kaynağı: [`results/geoid/`](results/geoid/) (N karşılaştırmaları),
[`results/kaggle_final_matrix/matrix_summary.md`](results/kaggle_final_matrix/matrix_summary.md)
(ana matris, 105 koşu), [`results/eksik_analizler/`](results/eksik_analizler/) (bootstrap, eğim RMS, ızgara),
[`results/kaggle_gps/`](results/kaggle_gps/) ve [`outputs/gsvs17_bakis_kaydi.md`](outputs/gsvs17_bakis_kaydi.md).

Koşu dosyaları ve eski tablolar ölçüyü yükseklik anomalisi (ζ) olarak yazar. İstasyonda aynı N − ζ terimi hem modele
hem gözleme girdiği için bu STD değerleri N için birebir aynıdır.

## Arazi modeline bağlılık

- **İntegrasyon yarıçapı.** RTM etkisi 60 km'ye kadar toplandı; bu yarıçap çalışma boyunca değiştirilmedi. Sonradan 200 km
  ile (5 tohum) yerel PINN 1,91 cm (60 km'de 1,65), DDN 1,98, klasik 2,47, ağsız taban 2,42 cm verir. Karşılaştırmaların
  yönü değişmez; yalnız mutlak değerler yarıçapa bağlıdır. Gravite artıkları yarıçapı seçmeye yetmez (fark en çok
  0,04 mGal). Ayrıntı: [`outputs/radius/results.csv`](outputs/radius/results.csv), `scripts/rtm_variants.py`.
- **Keskin kesimli referans yüzeyi** (18,5 km): ağsız taban yarıçaptan bağımsız olarak 2,12–2,14 cm.
  Kod: `src/pinngeoid/rtm_filters.py`, `scripts/rtm_variants.py --cut 18.5`.
- **N − ζ arazi terimleri** (Flury ve Rummel, 2009): `scripts/sep_terrain.py`. İstasyonlarda ortalama −1,8 cm,
  standart sapma 1,7 cm; eklenince bütün değerler yaklaşık 0,3 cm büyür, tabana göre kazanç değişmez. Ürüne eklenmedi.

## Yöntem

Kaldır–hesapla–geri ekle (remove–compute–restore):

1. **Kaldır.** Referans modelin (EIGEN-6C4, derece 2190) ve arazi etkisinin (RTM) gravite karşılığı ölçülerden
   çıkarılır. Karasal veri gravite anomalisi, havadan veri gravite bozukluğu olarak kullanılır. Karasal veriye
   atmosfer düzeltmesi uygulanır; aykırı noktalar yalnız gravite verisinden (yerel medyan) işaretlenir.
2. **Hesapla.** Kalan bozucu potansiyel T'yi küçük bir ağ öğrenir.
3. **Geri ekle.** ζ = (T_ağ + T_referans) / γ + ζ_RTM (Bruns; ara büyüklük).
4. **Jeoit yüksekliği.** N = ζ + (Δg_B / γ) · H. Δg_B basit Bouguer anomalisi (ρ = 2670 kg/m³), H yüksekliktir.
   İstasyonda ölçülen gravite ve nivelman yüksekliği, ızgarada karasal gravite verisi (2′ hücre medyanı, doğrusal
   enterpolasyon) ve arazi modeli kullanılır (`src/pinngeoid/geoid.py`). Arazi düzeltmesi içermeyen bir yaklaşımdır.

**Düzey:** bu bölümdeki formülle üretilen tek ağ ızgarası ve karşılaştırma betikleri GRS80'in W₀ = U₀ düzeyine göredir (GM farkından gelen sıfırıncı derece terimi dahil,
−(W₀ − U₀)/γ değil). IHRS değeri W₀ = 62 636 853,4 m²/s² için **+0,760 m** eklenir; `LocalPINN_N_1arcmin.isg`
dosyasında eklenmiştir. STD'ler ortalama çıkarılarak hesaplandığından etkilenmez.

**Yerel PINN** (`scripts/local_pinn/`): kalan potansiyel, 30 km aralıklı bir ızgaraya yerleştirilmiş 594 küçük ağın
yumuşak pencerelerle birleştirilmiş toplamıdır (ilk katman sinüs, ikinci tanh, genişlik 32; toplam 722.304 parametre).
Optimize edici SOAP, 2000 adım. Ağırlıklar: havadan veri 10, Laplace 1, T ön bilgisi 300 (derece 2190) veya 3 (1080).
Ayarlar GSVS17 puanı hesaplanmadan önce, ayrılmış gravite blokları ve sentetik bir alanla seçildi.

Aşağıdaki ağ, kayıp ve nihai ayar tek ağlı PINN içindir.

**Ağ** (`src/pinngeoid/models/mlp.py`): 4 gizli katman × 128, tanh. Girdi ECEF koordinatları (sabit normalleştirme)
ve sayısal yükseklik modelinden iki arazi kanalı. Başlangıçta T = 0 olacak şekilde, donmuş başlangıç kopyası çıkarılır.

**Kayıp** (`src/pinngeoid/train.py`):

| Terim | Ne yapar | Ağırlık |
|---|---|---|
| Karasal gravite | T'den hesaplanan anomali ile artık arasındaki fark; büyük anket başına bir ofset | 1 |
| Havadan gravite | Aynısı, gravite bozukluğu için | 1 |
| Laplace (yalnız PINN) | Arazinin üstündeki rastgele noktalarda ∇²T = 0 | 1000 |
| T ön bilgisi | Aynı noktalarda T'yi küçük tutar (ölçek 3 m²/s²); gravite yalnız T'nin türevlerini gördüğü için seviye kaymasını önler | 1 |

**Nihai ayar:** AdamW, öğrenme oranı 10⁻³ → 10⁻⁵, adımda 4096 gravite noktası (0,05° hücre ortalaması) ve 2048
kollokasyon noktası, tüm veriyle 3000 adım. Ayar 1,5° blok doğrulamasıyla seçildi.

**RTM** (`src/pinngeoid/rtm.py`): yoğunluk 2400 kg/m³, referans yüzey penceresi 7,5′ (yalnız gravite artığına bakılarak
seçildi). İstasyon referans yüzeyinin d kadar altındaysa harmonik süreklilik için graviteye Forsberg (1984) terimi
−4πGρd, potansiyele de bunun integrali olan −2πGρd² eklenir. İkinci terim sonsuz plaka yaklaşımıyla burada
türetilmiştir.

## Veri

Ham veri depoda **yoktur**; `scripts/download_data.py` ile `data/raw/` altına indirilir (yaklaşık 600 MB).
Adresler `configs/data_sources.yaml` içindedir (ISG, yedek olarak NGS).

| Veri | Kullanımı |
|---|---|
| Karasal gravite | eğitim |
| GRAV-D havadan gravite | eğitim |
| SRTM yükseklik modeli | RTM, arazi girdisi, kollokasyon alt sınırı |
| xGEOID17RefB | ilk referans model (karşılaştırma deneyleri) |
| Tarihsel GPS/nivelman | ek kontrol ve ek veri denemeleri |
| GSVS17 | yalnız doğrulama |
| Klasik model ızgaraları (ISG) | karşılaştırma |

Nihai referans model EIGEN-6C4 ayrıca [ICGEM](https://icgem.gfz-potsdam.de/)'den indirilir (yaklaşık 178 MB).

## Klasör yapısı

| Yol | İçerik |
|---|---|
| `src/pinngeoid/` | kütüphane: okuyucular (`io/`), referans alan (`ggm.py`), RTM, ağ, eğitim, değerlendirme |
| `scripts/` | veri hazırlama, eğitim, deneyler ve analiz (aşağıda) |
| `configs/` | bölge (`region/`), eğitim ayarları (`exp/`), veri adresleri |
| `data/` | indirilen ve işlenen veri (git'e girmez) |
| `outputs/` | koşu dosyaları, `results.parquet`, şekiller, GSVS17 bakış kaydı |
| `scripts/local_pinn/` | yerel PINN (tezin ana sonucu) ve ilgili deney betikleri; bkz. oradaki README |
| `scripts/klasik_ayarli/` | ayrılmış graviteyle ayarlanan klasik nokta kütle çözümü, çalıştırıldığı haliyle |
| `results/geoid/` | jeoit ızgaraları (yerel PINN ve tek ağ), haritalar ve N karşılaştırma tabloları |
| `results/` | nihai matrisin ve ek analizlerin sonuçları |
| `tests/` | birim testleri ve sentetik veriyle uçtan uca testler |

`scripts/` içindekiler:

| Grup | Betikler |
|---|---|
| Veri | `download_data.py`, `inspect_data.py`, `prepare.py`, `add_survey_groups.py`, `recompute_rtm_zeta.py` |
| Eğitim | `train.py` (tek koşu), `tune_sweep.py` (deney aşamaları), `run_stage_to.py`, `run_matrix.py` (ilk deney matrisi) |
| Karşılaştırma tabanı | `eval_refb_only.py`, `evaluate_classical.py`, `baselines.py`, `ml_residual.py`, `chain_cgs.py`, `rbf_solve.py`, `rbf_survey.py`, `air_correction.py`, `hybrid.py` |
| Ayar ve tanı | `tune_pseudo.py`, `tune_rbf.py`, `diagnose_pinn.py`, `diagnose_residuals.py`, `longwave_diag.py`, `check_rtm.py`, `ensemble_val.py`, `gpsbm_check.py` |
| Ek deneyler | `make_synth_labels.py`, `make_gpsbm_obs.py`, `uncertainty.py`, `calibrate_uncertainty.py`, `rescore_restore.py` |
| Jeoit modeli | `make_grid.py` (ζ ızgarası), `make_geoid.py` (N ızgarası ve bütün N karşılaştırmaları) |
| Analiz ve şekil | `summarize_matrix.py`, `summarize_a4.py`, `analyze_stations.py`, `make_figures.py`, `make_thesis_figs.py`, `make_model_figs.py`, `make_fig2.py`, `make_fig7.py` |
| Duyarlılık | `sens_gpsbm.py`, `sens_ml_gpsbm.py`, `sens_vertical.py`, `sens_normal_height.py`, `sens_psd.py`, `sens_eigen_overlap.py`, `sens_normal_height_compare.py`, `sens_gp.py` (çıktılar `outputs/duyarlilik/`) |

Her betiğin başındaki açıklama ne yaptığını ve nasıl çalıştırıldığını anlatır.

Koşu dosyalarındaki (`metrics.json`) git kimlikleri deponun taşınmadan önceki kimlikleridir; bu depodaki
karşılıkları [outputs/commit_map.tsv](outputs/commit_map.tsv) dosyasındadır.

## Kurulum

Python 3.10 veya üstü. Bütün komutlar depo kökünden çalıştırılır.

```bash
git clone https://github.com/Selin-Tepe/geoid-pinn && cd geoid-pinn
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
pip install torch                                       # CPU / CUDA seçimi: https://pytorch.org/get-started/locally/
pip install -e .
pytest -q                                               # 63 test
```

Yerel PINN sonuçları Python 3.13, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5 ve torch 2.16.0 (CPU) ile denetlendi.

`baselines.py` ve `ml_residual.py` ayrıca `pip install scikit-learn` ister.

Varsayılan cihaz, varsa CUDA, yoksa CPU'dur. Apple GPU (MPS) yalnız `--device mps` ile açılır; bazı Mac'lerde yakalanamayan
biçimde çöktüğü için önerilmez.

## Adım adım çalıştırma

### 1. Veriyi indir

```bash
python scripts/download_data.py
curl -L -o data/raw/EIGEN-6C4.gfc https://icgem.gfz-potsdam.de/getmodel/gfc/7fd8fe44aa1518cd79ca84300aef4b41ddb2364aef9e82b7cdaabdb60a9053f1/EIGEN-6C4.gfc
```

### 2. Hazırla (kaldır adımı)

```bash
python scripts/prepare.py --gfc data/raw/EIGEN-6C4.gfc --out data/processed/e6c4 --rtm-density 2400 --rtm-window 7.5
```

4 çekirdekte yaklaşık 7 dakika sürer. `data/processed/e6c4/` altında artık gravite, referans alan önbelleği, arazi tavanı
ve GSVS17 için RTM terimi oluşur. Eski deneyler başka işlenmiş kümeler kullanır (xGEOID17RefB, 1080 derece);
bunlar `prepare.py`'nin `--gfc`, `--nmax` ve `--out` seçenekleriyle üretilir, ayarları bakış kaydındadır. Bazı tanı
betikleri doğrudan `data/processed/` klasörünü okur.

### 3. Ağsız taban ve klasik modeller

```bash
python scripts/eval_refb_only.py --processed data/processed/e6c4
python scripts/evaluate_classical.py
```

### 4. Nihai PINN ve DDN

```bash
python scripts/run_stage_to.py --stage FINAL_EA --out outputs/yeni          # seed 0-2
python scripts/run_stage_to.py --stage FINAL_EA_SEEDS --out outputs/yeni    # seed 3-9
```

Depodaki `outputs/rerun/` bu koşuların kayıtlı çıktılarıdır (ağırlık dosyaları hariç).

Bir PINN koşusu 4 çekirdekli CPU'da yaklaşık 5 dakika sürer. Tek koşu için:

```bash
python scripts/train.py --mode pinn --seed 0 --processed data/processed/e6c4     # --help: bütün seçenekler
```

Aynı ayarla bitmiş bir koşu atlanır.

### Yerel PINN (tezin ana sonucu)

2. adımdaki `data/processed/e6c4` yeterlidir. Bir seed 4 çekirdekli CPU'da yaklaşık 6 dakika sürer.

```bash
for s in 0 1 2 3 4; do
  python scripts/local_pinn/final3.py pinn $s
  python scripts/local_pinn/final3.py ddn $s
done
python scripts/local_pinn/score_main.py         # ağsız taban, yerel PINN ve DDN: GSVS17 STD
python scripts/local_pinn/make_local_grid.py    # results/geoid/LocalPINN_N_1arcmin.isg
python scripts/local_pinn/make_product_grids.py # yükseklik anomalisi, Bouguer anomalisi ve fark ızgaraları
python scripts/rtm_variants.py --name r200 --radius 200     # başka arazi yarıçapı ile veri kümesi
PROC=r200 python scripts/local_pinn/final3.py pinn 0        # aynı eğitim o veriyle
PROC=r200 python scripts/local_pinn/classic_full.py         # ayarlı klasik çözüm, tüm veri
```

Ayrıntılar: [scripts/local_pinn/README.md](scripts/local_pinn/README.md).

### 5. Seyrek veri, ablasyon ve blok testi

Bu aşamalar GPU'da koşuldu (Kaggle T4; toplam matris yaklaşık 3,4 GPU saati):

```bash
python scripts/tune_sweep.py --stage FINAL_SPARSE --device cuda   # 40 koşu
python scripts/tune_sweep.py --stage FINAL_WL --device cuda       # 9 koşu
python scripts/tune_sweep.py --stage FINAL_BLOCK --device cuda    # 18 koşu
python scripts/summarize_matrix.py                                # outputs/matrix_summary.md
```

`--dry-run` komutları çalıştırmadan listeler. GPS/nivelman aşamaları (`FINAL_GPS*`) önce `make_gpsbm_obs.py`,
sentetik etiket aşaması (`FINAL_SYN`) önce `make_synth_labels.py` ister.

### 6. Jeoit modeli

```bash
python scripts/make_grid.py --runs outputs/yeni/runs --run 'PINN_A_nall_s0_*FINALea6c4_pinn_s0*'   # 1' zeta ızgarası
python scripts/make_geoid.py                                   # N ızgarası, haritalar ve tablolar -> results/geoid/
```

`make_geoid.py` eğitim yapmaz; depodaki zeta ızgarası ve kayıtlı koşularla yukarıdaki N sayılarını yeniden üretir
(ham veri gerekir, yaklaşık 30 saniye). Yeni koşular için `--runs outputs/yeni/runs` verilir.

### 7. Analiz ve şekiller

```bash
python scripts/analyze_stations.py        # kayıtlı koşulardan düzeltme, bootstrap, eğim RMS -> results/eksik_analizler/
```

Şekiller: `make_figures.py`, `make_thesis_figs.py`, `make_model_figs.py`, `make_fig2.py`, `make_fig7.py`.

### Görülmemiş gravite sınaması

Gravite verisinin %20'si bloklar halinde (0,1° veya 0,25°, tohum 2, 3, 4) eğitimden çıkarılır ve her çözümün bu veriyi
kestirimi ölçülür. GSVS17 okunmaz. Protokol [outputs/withheld/PROTOKOL.md](outputs/withheld/PROTOKOL.md), sonuçlar
[outputs/withheld/results.csv](outputs/withheld/results.csv) dosyasındadır.

Altı bölmenin ortalaması (karasal / uçak RMS, mGal), tezin arazi modeliyle: ağsız 5,27 / 2,59, klasik 4,70 / 2,12,
yerel DDN 4,81 / 2,33, yerel PINN 4,36 / 1,94. Arazi modeli referans yüzeyi keskin kesilirse: ağsız 4,16 / 1,93,
yerel PINN 3,76 / 1,67.

```bash
mkdir -p outputs/withheld
# her satır bir koşu (tek çekirdek)
while read -r job; do python scripts/local_pinn/withheld.py "$job"; done < scripts/local_pinn/withheld_jobs.txt
python scripts/local_pinn/classic_withheld.py          # ayarlı klasik çözüm, aynı altı bölme
```

## Doğrulama kuralları

- GSVS17 eğitimde ve erken durdurmada hiç kullanılmaz; bitmiş model bir kez skorlanır. Nihai ağ ve RTM ayarları
  gravite doğrulamasıyla seçildi; ilk geliştirme koşularının bir kısmında ise karar GSVS17 görüldükten sonra verildi
  (bakış kaydı, satır 1).
- Doğrulama, gravite verisinin bütün uzamsal bloklarının ayrılmasıyla yapılır (%20); rastgele nokta ayırma komşu
  noktalar yüzünden sızıntı yaratır. En iyi ağırlıklar geri yüklenir, eğitim–doğrulama farkı her koşuda kaydedilir.
- PINN ve DDN aynı seed'de aynı veri alt kümesini görür.
- GSVS17'de skorlanan yapılandırmalar, olumsuz olanlar dahil, numaralı bir bakış kaydında tutulur. [Bakış kaydı](outputs/gsvs17_bakis_kaydi.md)
  1–47. kayıtlarda 28 Aralık'a kadarki tek ağlı çalışmayı, 48–85. kayıtlarda (İngilizce, tezin ek malzemesiyle aynı)
  yerel PINN'i ve sonraki bakışları kapsar.

### GSVS17'nin etkilediği kararlar

GSVS17 saf bir test kümesi **değildir**. 28 Aralık'a kadar yaklaşık 620 koşu GSVS17'de skorlandı (yaklaşık 410'u ayar
seçmeyen tekrar ve sınamaydı) ve üç karar ondan etkilenmiştir:

1. **Referans model.** xGEOID17RefB'den EIGEN-6C4'e geçiş, GSVS17 artık haritasının incelenmesiyle başladı. Ana
   iyileşme bu karardan geldi.
2. **RTM potansiyel düzeltmesi.** Eksik terim, GSVS17 artıklarındaki bir sıçrama incelenirken bulundu. Terimin değeri
   uydurmayla değil türetmeyle belirlenir.
3. **PINN'de T ön bilgisi.** İlk nihai PINN skorları görüldükten sonra eklendi (önsüz PINN 34,7 cm çıkmıştı; `FINAL_PRIOR`).

Bu yüzden GSVS17 değerleri, hiç görülmemiş kontrol noktalarındaki doğruluk için iyimser olabilir.

## Sınırlılıklar

- Yerel PINN'in kazancı arazi modeline bağlıdır ve mutlak değerler RTM yarıçapına duyarlıdır (yukarıya bakın). Tek ağlı PINN ağsız tabandan ayrışmıyor.
- GSVS17 kör bir sınama değildir: birçok kez puanlandı ve yerel PINN tek ağın sonuçları görüldükten sonra tasarlandı.
- `results/geoid/` içindeki haritalar tek ağlı PINN ızgarasına aittir.
- Ana sonuç betikleri (`final3.py`, `score_main.py`, `make_local_grid.py`) ve görülmemiş gravite betikleri depo kökünden
  çalışır. Klasördeki diğer deney betikleri çalıştırıldıkları haliyle saklanır ve o makinenin dosya yollarını kullanır.
- Kontrol yükseklikleri nivelman düzeltmesine duyarlıdır: GSVS17 dosyasındaki ikinci (Remmer kırılma düzeltmeli)
  ortometrik yükseklik sütunuyla istasyonda yerel PINN 2,05, PINN 2,36, ağsız taban 2,48, DDN 2,55, CGS 2,28 cm (CGS'de 1,75 yerine).
- GSVS17 tek bir hattır (yaklaşık 37,2–37,7° K). Taban artığı yaklaşık 73 km boyunca ilişkili olduğundan 222 istasyon
  yaklaşık 11 bağımsız örneğe karşılık gelir. Sonuçlar bölgenin tamamına genellenemez.
- Sonuçlar Colorado içindir. Tek ağlı yöntem Auvergne'de (Fransa) de denendi; yöntemlerin sıralaması tekrarlanmadı.
- EIGEN-6C4 eğitimde kullanılan graviteyle örtüşen veri içeriyor olabilir; hangi noktaları kullandığı yayımlanmadığı için
  örtüşme ölçülemiyor. Dolaylı sınama (`scripts/sens_eigen_overlap.py`): modelin n > 300 bandındaki sinyali (17,7 mGal)
  bağımsız GRAV-D uçak verisiyle 2,8 mGal içinde uyuşuyor, yani model bu bölgede yüzey gravitesi bilgisi içeriyor
  (belgesine göre karalarda EGM2008).
- GSVS17 dışındaki 194 GPS/nivelman noktası ikinci doğrulama olarak ayırt edici değil: N farkının STD'si ağsız taban
  5,74, PINN 5,77, DDN 5,74, CGS 4,89 cm ([`gpsbm_N.csv`](results/geoid/gpsbm_N.csv)). Noktaların gürültüsü baskındır.
- GPS/nivelman artığıyla ML sonucu sağlam değil: GSVS17'ye 5 km'den yakın 10 nokta çıkarılınca GBM 1,97 cm'den
  2,26 cm'ye döner (`scripts/sens_ml_gpsbm.py`).
- Gel-git sistemi dönüşümü uygulanmadı. Olası bir sistem uyumsuzluğunun GSVS17 STD'sine etkisi en fazla 0,04 cm
  (`scripts/sens_vertical.py`). Modellerin sistemleri `outputs/gate_report.txt` içinde.
- N − ζ terimi basit Bouguer anomalisiyle hesaplanır; bu, nivelman yüksekliklerinin normal yüksekliğe tam
  dönüşümüyle 0,01 cm içinde aynı sonucu verir. Onun yerine CGS veya NGS ızgaralarının ayrımı kullanılsaydı STD'ler
  0,2–0,4 cm büyürdü (PINN tabandan 0,1–0,2 cm kötü, DDN yine PINN'den kötü).
- Karasal anomalide normal yerçekimi, normal yükseklik yerine ortometrik yükseklikte hesaplanır (ortalama 0,16 mGal
  fark). Düzeltilerek yeniden eğitildiğinde PINN'in STD'si en fazla 0,01 cm değişir (`scripts/sens_normal_height.py`).
- DDN'in PINN'den kötü olması uzun eğitimden kaynaklanmıyor: ikisi de aynı kuralla (blok ayırma + erken durdurma, 10
  tohum) eğitildiğinde PINN 2,22 ± 0,05, DDN 2,65 ± 0,42 cm (`outputs/sens_e10/`).
- Hataların dalga boyu dağılımı [`results/geoid/dalga_boyu_N.csv`](results/geoid/dalga_boyu_N.csv) içindedir.
- Belirsizlik haritası (`uncertainty.py`, medyan 3,5 cm) kalibre edilmiş bir güven aralığı değildir; büyük kısmı referans
  modelin küresel formal hatasından gelir. Yayımlanmış jeoit ızgaralarıyla karşılaştırması
  [`belirsizlik_N.csv`](results/geoid/belirsizlik_N.csv) içindedir (N − ζ teriminin hatası dahil değil).
- Seyrek veride (n = 1000) basit bir gradyan cezası DDN'in STD'sini 3,18'den 2,55 cm'ye indirir (PINN 2,27 cm,
  `scripts/sens_gp.py`). Yani PINN'in seyrek verideki üstünlüğünün büyük kısmı bir düzgünlük cezasıyla da elde
  edilebiliyor. Ceza ağırlığını gravite doğrulaması neredeyse ayıramıyor.
- DDN için dropout, CNN hibrit mimari ve değiştirilmiş çekirdekli Helmert yoğunlaştırması denenmedi.
