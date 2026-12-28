# Eksik analizlerin sayıları (28 Aralık, bu ortamda CPU'da yeniden koşuldu)

Veri: GSVS17 222 istasyon, ortalama çıkarılmış STD (cm, ddof=1). Koşular: FINAL_EA ayarı (EIGEN-6C4 2190 + RTM ρ 2400 / 7,5′, tüm gravite verisi, 3000 adım), PINN ve DDN seed 0–9. Betikler: `scripts/analyze_stations.py`, `make_grid.py`, `make_model_figs.py`, `make_thesis_figs.py`, `make_fig2.py`; çıktılar `results/eksik_analizler/`.

## Başlık
- Ağsız taban 2,20; PINN 2,205 ± 0,014 (10 seed); DDN 2,44 ± 0,23 (10 seed).
- Kaggle matrisi (ana sayı): PINN 2,20 ± 0,02, DDN 2,44 ± 0,14. CPU tekrarı aynı sonucu veriyor. DDN seed başına donanıma duyarlı (seed 0: 2,68 CPU, 2,49 Kaggle); PINN seed'leri kayıtla birebir tutuyor (seed 0: 2,18).

- Eşleşmiş seed karşılaştırması: Kaggle'da PINN 10/10 seed'de DDN'den iyi; CPU tekrarında 9/10 (seed 9: DDN 2,17, PINN 2,20). Tezde Kaggle sayısı kullanılacaksa bu fark da belirtilmeli.

## A1 Ağın tabana eklediği düzeltme c = ζ_ağ − ζ_taban
- PINN, istasyonlarda STD 0,35 cm (seed 0,25–0,43), maks |c−ort| 0,5–0,9 cm. Bölge ızgarasında (seed 0) STD 0,44, maks 1,8 cm.
- c ile taban artığı arasında korelasyon: PINN −0,07, DDN +0,03 (seed ortalaması). Regresyon eğimi ≈ −0,01 (PINN); yararlı bir düzeltme −1 civarı olurdu.
- PINN düzeltmeleri seed'ler arası tutarlı (r = 0,94), DDN düzeltmeleri değil (r = 0,17, min −0,86). DDN düzeltmesi daha büyük (seed başına STD 0,5–1,6 cm).
- Yorum: PINN seed'ler arası kararlı ama GSVS17 artığını azaltmayan küçük bir düzeltme öğreniyor; kazancı tabana göre değil DDN'e göre.

## A3 Blok-bootstrap (hat boyunca bitişik bloklar, 4000 tekrar, %95 GA, cm)
| blok | PINN − taban | DDN − PINN | DDN − taban |
|---|---|---|---|
| tek istasyon (iid) | 0,00 [−0,04, +0,05] | +0,23 [+0,17, +0,30] | +0,24 [+0,16, +0,31] |
| 10 km (39 blok) | 0,00 [−0,08, +0,08] | +0,23 [+0,09, +0,36] | +0,24 [+0,07, +0,38] |
| 25 km (16) | 0,00 [−0,11, +0,10] | +0,23 [+0,06, +0,37] | +0,24 [+0,03, +0,40] |
| 50 km (8) | 0,00 [−0,12, +0,10] | +0,23 [+0,04, +0,37] | +0,24 [+0,01, +0,38] |
- Taban artığının özilintisi ~73 km, etkin bağımsız örnek ≈ 11 / 222. GSVS17'nin kendi ~1,2 cm doğruluğu bu aralıklara dahil değil.

## B2 Eğim RMS (mm/km)
| baz km | taban | PINN | DDN |
|---|---|---|---|
| 0–1 | 13,25 | 13,11 ± 0,02 | 13,12 ± 0,12 |
| 1–2 | 5,82 | 5,80 | 5,83 |
| 2–5 | 4,43 | 4,40 | 4,45 |
| 5–10 | 3,35 | 3,32 | 3,39 ± 0,07 |
| 10–20 | 2,10 | 2,05 | 2,14 ± 0,10 |
| 20–50 | 0,88 | 0,87 | 0,94 ± 0,08 |
| 50–100 | 0,47 | 0,48 | 0,53 ± 0,05 |
| 100–200 | 0,26 | 0,26 | 0,29 ± 0,03 |
| 200–500 | 0,11 | 0,11 | 0,13 ± 0,02 |

## B8 Mekânsal blok testi, ağsız taban (cm, ddof=0)
| bant | n içi/dışı | taban içi | taban dışı | PINN dışı | DDN dışı |
|---|---|---|---|---|---|
| 252–253 | 58/164 | 1,59 | 2,33 | 2,41 | 3,17 |
| 253–254 | 86/136 | 2,10 | 1,82 | 1,89 | 2,49 |
| 254–255,3 | 78/144 | 1,97 | 2,15 | 2,08 | 2,67 |

## B6 PINN ızgarası ve yayımlı modellerle fark
- Izgara: `PINN_FINAL_EA_s0_1arcmin.isg` (CGS ile aynı 1′ düğümler, ζ, tide-free). Seed 0.
- PINN − model (ortak alan 64.800 düğüm, ortalama çıkarılmış), STD / maks: CGS 3,74 / 29,0; NGS 3,02 / 13,1; ITU LSMHA 3,82 / 27,1; ITU LSMSA 3,76 / 27,7 cm. Taban için 3,68 / 3,13 / 3,98 / 3,94 STD.

## B1 Maliyet
- 105 koşu toplam 3,38 GPU saati (PINN 2,82 sa). wall_s: PINN ~204 s, DDN ~54 s (tüm veri). GPU modeli kayıtta yok.
- T4 on-demand: AWS g4dn.xlarge 0,53 $/sa, Google 0,42 $/GPU-sa, medyan 0,70 $ (getdeploying.com, 27.12.2026). Matris ≈ 1,4–2,4 $, tek PINN ≈ 0,03 $.
- Arazi gravite ölçme maliyeti için kaynak bulunamadı: kıyas yapılmadı.
- CPU (4 çekirdek): PINN 266 s, DDN ~75 s.

## B9 / C3
- GSVS17 SSN 1–223, 77 yok; yayımlanan xlsx'te 222 satır, istasyon çıkarılmadı.
- EIGEN-6C4 (ICGEM başlığı): ≤370 derece kara verisi EGM2008 geoit ızgarası, 371–2190 DTU10 gravite anomalisi ızgarası. NGS karasal gravitesiyle örtüşme doğrulanamadı.

## B4 notu
- PINN = DDN + Laplace; "yalnız temel denklem" = DDN, "yalnız Laplace" gravite verisiz anlamsız. w_L süpürmesi (0/10/100/1000/10000) bu ablasyonu zaten karşılıyor. Eksik tek kısıt: T önseli (w_T=1); önselsiz PINN koşuları çalışıyor (aşağıdaki A4 bölümü).

## A4 DDN adil mi? ve B4 (n = 1000 karasal nokta, hold-out + erken durdurma, seed 0–2, GSVS17 ζ STD cm)
| model | STD | not |
|---|---|---|
| PINN (nihai ayar) | 2,27 ± 0,04 | Kaggle matrisi: 2,27 ± 0,10 (5 seed) |
| DDN (nihai ayar) | 3,33 ± 0,64 | Kaggle: 3,23 ± 0,64 (5 seed) |
| DDN + weight decay 1 | 3,15 ± 0,80 | decay başlangıç ağırlıklarına, yani T = 0'a doğru |
| DDN + weight decay 10 | 3,47 ± 1,19 | |
| DDN küçük ağ (3 × 32) | 3,17 ± 0,49 | |
| PINN, T önseli yok (w_T = 0) | 8,02 ± 1,12 | |
- Denenen iki başka düzenlileştirici (weight decay, küçük ağ) DDN'i PINN düzeyine getirmiyor; dropout ve gradyan cezası denenmedi. Dolayısıyla "herhangi bir düzenlileştirici aynı kazancı verir" denemez, ama "yalnız Laplace verebilir" de gösterilmiş değil.
- T önseli kaldırılınca PINN 8 cm'e çıkıyor: PINN'in sonucu Laplace + T önseli birlikte. Doğrulama gravitesi bunu göremiyor (val kazancı aynı, ~0,088): gravite yalnız T'nin türevlerini kısıtlıyor.
- **A2 için ek:** `tune_sweep.py`'deki FINAL_PRIOR notuna göre PINN'e T önseli ilk final GSVS17 skorları görüldükten SONRA eklendi. Tezde "GSVS17'den etkilenen kararlar" listesine referans model seçimi ve RTM düzeltmesiyle birlikte bunu da yaz.
- Bu koşular 18 yeni GSVS17 bakışıdır (bakış kaydına eklendi); hiçbiri ayar seçmek için kullanılmadı. Nihai tekrar 20 koşu + eğri için 4 koşu da bakıştır.

## Şekil 7 (eğitim/doğrulama eğrisi)
FINAL_E (hold-out + erken durdurma), seed 0–1: PINN 2,25 / 2,30 cm, DDN 2,56 / 3,09 cm. DDN'in en iyi adımı 160–280 ve seed 0'da sonrasında doğrulama hatası yükseliyor (aşırı öğrenme); PINN'de 1940–2800 ve yükselme yok. Eğitim ve doğrulama eğrileri farklı blokların verisi olduğundan seviyeleri birbiriyle değil, her eğri kendi başlangıcıyla kıyaslanmalı.
