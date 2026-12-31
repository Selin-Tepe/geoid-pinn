# Yerel (sonlu tabanlı) PINN: tezin ana sonucu

30 km aralıklı bir ızgaraya yerleştirilmiş 594 küçük ağ, yumuşak pencerelerle birleştirilir. Yumuşak Laplace cezası,
SOAP optimize edici, bozucu potansiyele ön bilgi. Donmuş ayar `frozen2190.json` dosyasındadır.

## Ana sonucu yeniden üretmek

Depo kökünden, `data/processed/e6c4` hazırlandıktan sonra (ana README, 1. ve 2. adımlar):

```bash
for s in 0 1 2 3 4; do
  python scripts/local_pinn/final3.py pinn $s      # -> outputs/local_pinn/final3/pinn_s$s.npz, .pt
  python scripts/local_pinn/final3.py ddn $s       # aynı ağ, Laplace ağırlığı 0
done
python scripts/local_pinn/score_main.py            # GSVS17: ağsız taban, yerel PINN, yerel DDN
python scripts/local_pinn/make_local_grid.py       # -> results/geoid/LocalPINN_N_1arcmin.isg
```

`final3.py` GSVS17 gözlemlerini okumaz, yalnız istasyon konumlarını kullanır. Farklı donanım ve torch sürümlerinde
sonuçlar küçük miktarda değişebilir.

| Dosya | İçerik |
|---|---|
| `common.py` | veri okuma, koordinatlar, veri bölmeleri |
| `fb.py` | ağ, SOAP ve eğitim |
| `final3.py`, `frozen2190.json` | ana sonucun eğitimi ve donmuş ayarı (derece 2190) |
| `score_main.py` | ana sonucun GSVS17 puanı |
| `make_local_grid.py` | ana sonucun 1′ jeoit ızgarası |
| `withheld.py`, `withheld_jobs.txt` | görülmemiş gravite koşuları (yerel PINN, DDN, Adam ve büyük ağ ablasyonu) |
| `classic_withheld.py` | ayarlı klasik nokta kütle çözümünün aynı bölmelerdeki hatası |
| `classic_full.py` | aynı klasik çözüm, tüm veriyle GSVS17 |
| `make_product_grids.py` | yükseklik anomalisi ve Bouguer anomalisi ızgaraları |
| `sparse_local.py` | yerel PINN ve DDN, 500 karasal noktayla (protokol `outputs/sparse_local/`) |

## Diğer betikler: deney kaydı

Klasördeki öteki dosyalar (`run*.py`, `fb2.py`, `final*.py`, `score*.py`, `gps*.py`, `thesis*.py` ve diğerleri) ayar
seçimi, derece 1080 deneyi, ek kontroller ve analizler için koşuldukları haliyle saklanır. Bir kısmı depoda olmayan ara
dosyaları ve koşuldukları makinenin klasör yollarını kullanır; depodan doğrudan çalışmazlar.
