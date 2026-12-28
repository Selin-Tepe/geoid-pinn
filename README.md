# pinn-geoid-colorado

GEO4902E tasarım projesi: Colorado 1 cm jeoit deneyi bölgesinde fizik bilgili sinir ağı (PINN) ile (kuazi)jeoit modeli.
PINN, aynı ağın fizik kısıtsız hali (DDN) ve klasik modellerle (ITU LSMSA/LSMHA, CGS, NGS) GSVS17 doğrulama hattında
aynı kodla karşılaştırılır. GSVS17 eğitimde, ayar seçiminde ve erken durdurmada kullanılmaz.

Yöntem: kaldır–hesapla–geri ekle. Referans model (EIGEN-6C4, 2190 derece) ve arazi etkisi (RTM) gravite verisinden çıkarılır,
kalan bozucu potansiyeli küçük bir ağ (tanh, 4 × 128) öğrenir; PINN'de arazinin üstünde Laplace denklemi de kayıp terimidir.

## Sonuçlar

GSVS17 ζ (yükseklik anomalisi) standart sapması, ortalama çıkarılmış, 222 istasyon, cm (küçük olan iyi):

| Model | STD |
|---|---|
| CGS | 1,75 |
| NGS | 2,47 |
| ITU LSMHA | 2,94 |
| ITU LSMSA | 3,05 |
| Ağsız taban (EIGEN-6C4 + RTM) | 2,20 |
| **PINN**, tüm veri, 10 seed | **2,20 ± 0,02** |
| DDN, tüm veri, 10 seed | 2,44 ± 0,14 |

- PINN, DDN'den tutarlı biçimde iyi (10/10 seed) ve çok daha kararlı, ancak ağsız tabandan ayrışmıyor.
- Karasal veri 500 noktaya indirildiğinde PINN 2,30 ± 0,19, DDN 3,40 ± 0,87.
- DDN'in tek tek seed sonuçları donanıma duyarlı (seed 0: GPU'da 2,49, CPU'da 2,68); PINN'inki değil.

Ayrıntı: [`results/kaggle_final_matrix/matrix_summary.md`](results/kaggle_final_matrix/matrix_summary.md) (ana matris, 105 koşu),
[`results/eksik_analizler/`](results/eksik_analizler/) (ek analizler) ve
[`docs/gsvs17_bakis_kaydi.md`](docs/gsvs17_bakis_kaydi.md) (GSVS17'de skorlanan her yapılandırma, olumsuz sonuçlar dahil).

## Kurulum

Python 3.10 veya üstü. Komutlar depo kökünden çalıştırılır.

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
pip install torch            # CPU / CUDA seçimi: https://pytorch.org/get-started/locally/
pip install -e .
pytest -q                    # 60 test
```

## Veri

```bash
python scripts/download_data.py      # yaklaşık 740 MB, data/raw/ altına (git'e eklenmez)
curl -L -o data/raw/EIGEN-6C4.gfc https://icgem.gfz-potsdam.de/getmodel/gfc/7fd8fe44aa1518cd79ca84300aef4b41ddb2364aef9e82b7cdaabdb60a9053f1/EIGEN-6C4.gfc
python scripts/prepare.py --gfc data/raw/EIGEN-6C4.gfc --out data/processed/e6c4 --rtm-density 2400 --rtm-window 7.5
```

Kaynaklar `configs/data_sources.yaml` içinde (NGS ve ISG açık erişim sayfaları). Hazırlık 4 çekirdekte yaklaşık 7 dakika sürer.

## Çalıştırma

```bash
# Ağsız taban ve klasik modeller
python scripts/eval_refb_only.py --processed data/processed/e6c4
python scripts/evaluate_classical.py

# Nihai PINN ve DDN (tüm veri; seed 0-2, sonra 3-9). PINN koşusu CPU'da yaklaşık 5 dakika.
python scripts/run_stage_to.py --stage FINAL_EA --out outputs/rerun
python scripts/run_stage_to.py --stage FINAL_EA_SEEDS --out outputs/rerun

# Tek koşu (tüm seçenekler: --help)
python scripts/train.py --mode pinn --seed 0 --processed data/processed/e6c4
```

Seyrek veri, Laplace ağırlığı ve mekânsal blok deneyleri `scripts/tune_sweep.py` içindeki `FINAL_SPARSE`, `FINAL_WL`,
`FINAL_BLOCK` aşamalarıdır; GPU'da çalıştırmak için [`docs/kaggle_rehberi.md`](docs/kaggle_rehberi.md). Her GSVS17 skoru
bakış kaydına eklenir.

Analiz ve şekiller: `scripts/analyze_stations.py` (düzeltme, bootstrap, eğim RMS), `scripts/make_grid.py` (1′ ISG ızgarası),
`scripts/make_figures.py`, `make_thesis_figs.py`, `make_model_figs.py`, `make_fig2.py`, `make_fig7.py` (şekiller).

## Depo düzeni

| Klasör | İçerik |
|---|---|
| `src/pinngeoid/` | kütüphane: okuyucular, referans alan ve RTM, ağ, eğitim, değerlendirme |
| `scripts/` | veri hazırlama, eğitim, deneyler (olumsuz sonuç verenler dahil), analiz |
| `configs/` | bölge, veri kaynakları ve eğitim ayarları |
| `tests/` | birim testleri ve sentetik veriyle uçtan uca testler |
| `results/`, `outputs/` | kayıtlı sonuçlar ve koşu dosyaları |
| `docs/` | plan, bakış kaydı, aşırı öğrenme protokolü, çalışma notları |

## Bilinen sınırlar

- Gel-git sistemi dönüşümü uygulanmadı (doğrulanmış formül yok); modellerin sistemleri `outputs/gate_report.txt` içinde.
- GSVS17 tek bir hat (yaklaşık 37,2–37,7° K enlemi); sonuçlar bölgenin tamamına genellenemez.
