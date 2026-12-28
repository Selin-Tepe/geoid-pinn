## Başlık sayıları (cm, ortalama çıkarılmış STD, ddof=1, n=222)
- Ağsız taban (EIGEN-6C4+RTM): 2.202
- PINN: 2.205 ± 0.014 (seed 10: 2.18, 2.20, 2.19, 2.21, 2.21, 2.23, 2.22, 2.21, 2.22, 2.20)
- DDN: 2.438 ± 0.227 (seed 10: 2.68, 2.24, 2.35, 2.90, 2.50, 2.49, 2.25, 2.51, 2.29, 2.17)

## A1. Ağın taban üzerine eklediği düzeltme c = ζ_ağ − ζ_taban (istasyonlarda)
| model | seed | STD(c) cm | maks |c−ort| cm | ort(c) cm | korelasyon(c, taban artığı) | regresyon eğimi c~e_b | STD(taban)→STD(ağ) |
|---|---|---|---|---|---|---|---|---|
| ddn | 0 | 1.06 | 2.09 | +0.02 | +0.26 | +0.12 | 2.20→2.68 |
| ddn | 1 | 0.66 | 1.14 | +0.34 | -0.09 | -0.03 | 2.20→2.24 |
| ddn | 2 | 1.02 | 2.58 | +0.55 | -0.08 | -0.04 | 2.20→2.35 |
| ddn | 3 | 1.44 | 3.89 | +0.04 | +0.24 | +0.15 | 2.20→2.90 |
| ddn | 4 | 0.77 | 1.54 | +0.84 | +0.24 | +0.08 | 2.20→2.50 |
| ddn | 5 | 1.55 | 3.74 | +1.00 | -0.15 | -0.11 | 2.20→2.49 |
| ddn | 6 | 0.67 | 1.29 | +0.57 | -0.08 | -0.03 | 2.20→2.25 |
| ddn | 7 | 1.07 | 2.29 | +0.47 | +0.07 | +0.03 | 2.20→2.51 |
| ddn | 8 | 1.13 | 2.17 | +0.23 | -0.18 | -0.09 | 2.20→2.29 |
| ddn | 9 | 0.50 | 1.16 | +0.16 | -0.19 | -0.04 | 2.20→2.17 |
| pinn | 0 | 0.37 | 0.69 | +0.47 | -0.14 | -0.02 | 2.20→2.18 |
| pinn | 1 | 0.36 | 0.70 | +0.52 | -0.09 | -0.01 | 2.20→2.20 |
| pinn | 2 | 0.39 | 0.81 | +0.50 | -0.12 | -0.02 | 2.20→2.19 |
| pinn | 3 | 0.30 | 0.62 | +0.57 | -0.04 | -0.01 | 2.20→2.21 |
| pinn | 4 | 0.32 | 0.72 | +0.78 | -0.06 | -0.01 | 2.20→2.21 |
| pinn | 5 | 0.43 | 0.94 | +0.29 | -0.04 | -0.01 | 2.20→2.23 |
| pinn | 6 | 0.41 | 0.80 | +0.30 | -0.06 | -0.01 | 2.20→2.22 |
| pinn | 7 | 0.25 | 0.52 | +0.45 | -0.03 | -0.00 | 2.20→2.21 |
| pinn | 8 | 0.36 | 0.83 | +0.57 | -0.04 | -0.01 | 2.20→2.22 |
| pinn | 9 | 0.38 | 0.72 | +0.72 | -0.10 | -0.02 | 2.20→2.20 |

Seed ortalaması: STD(c_PINN) = 0.35 cm, STD(c_DDN) = 0.55 cm; korelasyon(c_PINN, c_DDN) = +0.24; korelasyon(c_PINN, e_taban) = -0.07, korelasyon(c_DDN, e_taban) = +0.03
PINN seed'leri arası düzeltme korelasyonu (ort): +0.94 (min +0.76)
DDN seed'leri arası düzeltme korelasyonu (ort): +0.17 (min -0.86)

Taban artığının hat boyu özilintisi: ilk sıfır geçişi 45 istasyon (~72.9 km); etkin bağımsız örnek ≈ 11 / 222

## A3. İstasyon düzeyi blok-bootstrap (hat boyunca bitişik bloklar, 4000 tekrar; seed ortalaması üzerinden)
| blok uzunluğu | blok sayısı | PINN − taban (cm) [%95 GA] | DDN − PINN (cm) [%95 GA] | DDN − taban (cm) [%95 GA] |
|---|---|---|---|---|
| tek istasyon (iid, karşılaştırma) | 222 | +0.00 [-0.04, +0.05] | +0.23 [+0.17, +0.30] | +0.24 [+0.16, +0.31] |
| 10 km | 39 | +0.00 [-0.08, +0.08] | +0.23 [+0.09, +0.36] | +0.24 [+0.07, +0.38] |
| 25 km | 16 | +0.00 [-0.11, +0.10] | +0.23 [+0.06, +0.37] | +0.24 [+0.03, +0.40] |
| 50 km | 8 | +0.00 [-0.12, +0.10] | +0.23 [+0.04, +0.37] | +0.24 [+0.01, +0.38] |

Not: GSVS17'nin kendi doğruluğu ~1,2 cm; bootstrap yalnız istasyon örneklemesini (ve eğitim seed'lerini) kapsar, ölçü gürültüsünü değil.

## B2. Eğim RMS (mm/km), baz uzunluğu sınıfına göre (seed ortalaması ± sd)
| baz (km) | taban | PINN | DDN |
|---|---|---|---|
| 0–1 | 13.25 | 13.11 ± 0.02 | 13.12 ± 0.12 |
| 1–2 | 5.82 | 5.80 ± 0.00 | 5.83 ± 0.05 |
| 2–5 | 4.43 | 4.40 ± 0.00 | 4.45 ± 0.06 |
| 5–10 | 3.35 | 3.32 ± 0.00 | 3.39 ± 0.07 |
| 10–20 | 2.10 | 2.05 ± 0.01 | 2.14 ± 0.10 |
| 20–50 | 0.88 | 0.87 ± 0.00 | 0.94 ± 0.08 |
| 50–100 | 0.47 | 0.48 ± 0.00 | 0.53 ± 0.05 |
| 100–200 | 0.26 | 0.26 ± 0.00 | 0.29 ± 0.03 |
| 200–500 | 0.11 | 0.11 ± 0.00 | 0.13 ± 0.02 |

## B8. Mekânsal blok testi: ağsız tabanın bant içi/dışı STD (cm, ddof=0, train.py ile aynı tanım)
| bant (boylam) | n içi | n dışı | taban içi | taban dışı |
|---|---|---|---|---|
| 252–253 | 58 | 164 | 1.59 | 2.33 |
| 253–254 | 86 | 136 | 2.10 | 1.82 |
| 254–255.3 | 78 | 144 | 1.97 | 2.15 |