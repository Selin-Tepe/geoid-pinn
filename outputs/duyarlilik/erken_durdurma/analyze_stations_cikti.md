## Başlık sayıları (cm, ortalama çıkarılmış STD, ddof=1, n=222)
- Ağsız taban (EIGEN-6C4+RTM): 2.202
- PINN: 2.220 ± 0.047 (seed 10: 2.25, 2.30, 2.23, 2.20, 2.18, 2.19, 2.28, 2.21, 2.14, 2.22)
- DDN: 2.654 ± 0.421 (seed 10: 2.56, 3.09, 2.54, 3.63, 2.74, 2.55, 2.23, 2.53, 2.25, 2.42)

## A1. Ağın taban üzerine eklediği düzeltme c = ζ_ağ − ζ_taban (istasyonlarda)
| model | seed | STD(c) cm | maks |c−ort| cm | ort(c) cm | korelasyon(c, taban artığı) | regresyon eğimi c~e_b | STD(taban)→STD(ağ) |
|---|---|---|---|---|---|---|---|---|
| ddn | 0 | 1.65 | 3.61 | -1.24 | -0.14 | -0.10 | 2.20→2.56 |
| ddn | 1 | 1.92 | 3.56 | +0.68 | +0.12 | +0.10 | 2.20→3.09 |
| ddn | 2 | 1.33 | 2.88 | +1.59 | -0.03 | -0.02 | 2.20→2.54 |
| ddn | 3 | 3.27 | 8.02 | -1.35 | -0.17 | -0.25 | 2.20→3.63 |
| ddn | 4 | 1.85 | 3.44 | -1.30 | -0.09 | -0.08 | 2.20→2.74 |
| ddn | 5 | 0.85 | 2.55 | -1.45 | +0.24 | +0.09 | 2.20→2.55 |
| ddn | 6 | 0.45 | 0.86 | +1.03 | -0.04 | -0.01 | 2.20→2.23 |
| ddn | 7 | 1.69 | 4.03 | -1.58 | -0.18 | -0.14 | 2.20→2.53 |
| ddn | 8 | 0.95 | 1.92 | +2.30 | -0.17 | -0.07 | 2.20→2.25 |
| ddn | 9 | 0.92 | 1.79 | +0.04 | +0.04 | +0.02 | 2.20→2.42 |
| pinn | 0 | 0.54 | 1.12 | +0.90 | -0.03 | -0.01 | 2.20→2.25 |
| pinn | 1 | 0.41 | 1.02 | +0.61 | +0.15 | +0.03 | 2.20→2.30 |
| pinn | 2 | 0.33 | 0.67 | +0.38 | -0.01 | -0.00 | 2.20→2.23 |
| pinn | 3 | 0.28 | 0.61 | +1.04 | -0.06 | -0.01 | 2.20→2.20 |
| pinn | 4 | 0.31 | 0.63 | +0.58 | -0.15 | -0.02 | 2.20→2.18 |
| pinn | 5 | 0.41 | 0.90 | +0.24 | -0.13 | -0.02 | 2.20→2.19 |
| pinn | 6 | 0.31 | 0.73 | +0.35 | +0.18 | +0.03 | 2.20→2.28 |
| pinn | 7 | 0.27 | 0.58 | +1.04 | -0.03 | -0.00 | 2.20→2.21 |
| pinn | 8 | 0.53 | 0.96 | -0.13 | -0.23 | -0.06 | 2.20→2.14 |
| pinn | 9 | 0.37 | 0.72 | +0.26 | -0.03 | -0.00 | 2.20→2.22 |

Seed ortalaması: STD(c_PINN) = 0.35 cm, STD(c_DDN) = 0.68 cm; korelasyon(c_PINN, c_DDN) = -0.78; korelasyon(c_PINN, e_taban) = -0.04, korelasyon(c_DDN, e_taban) = -0.14
PINN seed'leri arası düzeltme korelasyonu (ort): +0.87 (min +0.55)
DDN seed'leri arası düzeltme korelasyonu (ort): +0.04 (min -0.95)

Taban artığının hat boyu özilintisi: ilk sıfır geçişi 45 istasyon (~72.9 km); etkin bağımsız örnek ≈ 11 / 222

## A3. İstasyon düzeyi blok-bootstrap (hat boyunca bitişik bloklar, 4000 tekrar; seed ortalaması üzerinden)
| blok uzunluğu | blok sayısı | PINN − taban (cm) [%95 GA] | DDN − PINN (cm) [%95 GA] | DDN − taban (cm) [%95 GA] |
|---|---|---|---|---|
| tek istasyon (iid, karşılaştırma) | 222 | +0.02 [-0.02, +0.06] | +0.43 [+0.32, +0.55] | +0.45 [+0.36, +0.54] |
| 10 km | 39 | +0.02 [-0.07, +0.10] | +0.43 [+0.19, +0.68] | +0.45 [+0.24, +0.66] |
| 25 km | 16 | +0.02 [-0.09, +0.11] | +0.43 [+0.10, +0.77] | +0.45 [+0.17, +0.74] |
| 50 km | 8 | +0.02 [-0.10, +0.12] | +0.43 [+0.13, +0.72] | +0.45 [+0.20, +0.69] |

Not: GSVS17'nin kendi doğruluğu ~1,2 cm; bootstrap yalnız istasyon örneklemesini (ve eğitim seed'lerini) kapsar, ölçü gürültüsünü değil.

## B2. Eğim RMS (mm/km), baz uzunluğu sınıfına göre (seed ortalaması ± sd)
| baz (km) | taban | PINN | DDN |
|---|---|---|---|
| 0–1 | 13.25 | 13.12 ± 0.03 | 13.49 ± 0.56 |
| 1–2 | 5.82 | 5.80 ± 0.01 | 5.98 ± 0.21 |
| 2–5 | 4.43 | 4.40 ± 0.01 | 4.65 ± 0.26 |
| 5–10 | 3.35 | 3.32 ± 0.01 | 3.59 ± 0.28 |
| 10–20 | 2.10 | 2.05 ± 0.01 | 2.40 ± 0.40 |
| 20–50 | 0.88 | 0.87 ± 0.01 | 1.17 ± 0.34 |
| 50–100 | 0.47 | 0.48 ± 0.01 | 0.52 ± 0.05 |
| 100–200 | 0.26 | 0.26 ± 0.01 | 0.31 ± 0.05 |
| 200–500 | 0.11 | 0.11 ± 0.01 | 0.16 ± 0.05 |

## B8. Mekânsal blok testi: ağsız tabanın bant içi/dışı STD (cm, ddof=0, train.py ile aynı tanım)
| bant (boylam) | n içi | n dışı | taban içi | taban dışı |
|---|---|---|---|---|
| 252–253 | 58 | 164 | 1.59 | 2.33 |
| 253–254 | 86 | 136 | 2.10 | 1.82 |
| 254–255.3 | 78 | 144 | 1.97 | 2.15 |