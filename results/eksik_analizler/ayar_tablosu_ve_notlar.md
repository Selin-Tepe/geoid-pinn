# Nihai ayar tablosu (B10) ve kayıt temizliği notları (A5/A6)

Kaynak: `outputs/rerun/runs/*/config.json` (FINAL_EA), `scripts/tune_sweep.py`, `src/pinngeoid/train.py` varsayılanları. PINN ve DDN yalnız w_L'de ayrışır.

| Öğe | PINN (FINAL_EA) | DDN | Not |
|---|---|---|---|
| Referans | EIGEN-6C4, derece 2190, tide-free | aynı | RTM ρ = 2400 kg/m³, referans yüzey penceresi 7,5′ (yalnız gravite artığına göre seçildi) |
| Mimari | düz MLP (arch A): 4 gizli katman × 128, tanh | aynı | Fourier öznitelik yok; eğitilebilir parametre 50.433 (kayıttaki 100.866 donmuş başlangıç kopyasını da sayar) |
| Girdi | ECEF (sabit afin normalleştirme) + 2 yer şekli kanalı (DEM, 0,05° ızgarada σ = 1 ve 6 hücre) | aynı | local-feat 1; yalnız DEM kullanır |
| Çıkış | artık potansiyel T, ölçek 10 m²/s² | aynı | |
| Optimizer | AdamW (weight decay 0), lr 1e-3 → 1e-5 üstel azalma | aynı | fit_bias parametresi lr × 10 |
| Adım | 3000 (tüm veri, hold-out/erken durdurma yok) | aynı | hold-out aşamalarında (FINAL_E, FINAL_SPARSE): ≤ 6000, val her 20 adımda, patience 50, min 2000 |
| Veri batch | 4096 gravite noktası/adım (0,05° hücre ortalaması sonrası; tüm veri 19.293 satır) | aynı | w_g = 1 (karasal), w_d = 1 (havadan) |
| Kollokasyon | 2048 nokta, her 200 adımda yenilenir; arazi tavanı ile 8000 m arası hacim (kütlesiz) | yalnız T önseli için | w_L = 1000, α_L = 1e-8 s⁻² (Laplace) |
| T önseli | w_T = 1, α_T = 3 m²/s² | aynı | kollokasyon noktalarında |
| Karasal ofset | fit_bias = 2 (büyük anket başına ofset) | aynı | |
| Doğrulama (ayar aşaması) | 1,5° blok hold-out, %20 | aynı | GSVS17 hiç kullanılmadı |
| Seed | 0–9 | 0–9 | |
| Hassasiyet | float32 | | |
| Donanım/süre | Kaggle GPU (model kayıtta yok): PINN ~204 s, DDN ~54 s; bu ortam CPU 4 çekirdek: ~266 s / ~75 s | | |

Fourier ölçeği: kullanılmadı (arch A). Aktivasyon: tanh. Gelecek/negatif aşamalar (FINAL_EA1080: arch C, σ = 4, w_d = 10, w_T = 0,01, w_L = 10) ayrı.

## A5 Kod ve dal
- Son kod `claude/project-thread-yk7s2c` dalında; bu dal (`claude/project-thread-o52z22`) onun üzerine kuruldu ve eksik analiz betiklerini ekler. `main` 6 Aralık'ta kaldı: PR ile birleştirilmesi gerekir (`final` etiketi birleştirmeden sonra elle).
- `scripts/diagnose_pinn.py`, `scripts/hybrid.py`, `scripts/uncertainty.py`, `scripts/calibrate_uncertainty.py` bu dalda mevcut (doğrulandı: dosya listesi).

## A6 Eski/çelişen dosyalar (tezde sayı olarak kullanılmamalı)
- `sparse_results_24.csv`, `mac_sparse_16of24.zip`: eski CPU koşuları (PINN 3,1–5,3, DDN 5,7–16,6 cm), düzeltme öncesi. Nihai matrisle çelişir.
- `ozet_9aralik*.md`, `final_gsvs17_sonuclari*.md`: eski sürümler (ör. önselsiz PINN 34,7 cm); yalnız "ilk final koşuda seviye kayması, T önseli eklendi" hikâyesi için.
- `tez/ozet_tez.md` (10 Aralık) sayıları güncel değil: PINN 2,19 ± 0,01 (3 seed) yerine 2,20 ± 0,02 (10 seed), DDN 2,41 yerine 2,44 ± 0,14, harmonik 2,55.
- Güncel sayı kaynağı: `results/kaggle_final_matrix/matrix_summary.md` ve `results/eksik_analizler/sayilar_28aralik.md`.
