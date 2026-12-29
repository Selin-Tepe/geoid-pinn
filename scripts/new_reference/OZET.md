# Yeni referans modelle PINN: sonuç (29 Aralık 2026)

**Referans modeli değiştirmek 2 cm'nin altına indirmedi.** SGG-UGM-2 ile yeni PINN 2,26 cm, WHU-CASM-UGM2025 ile 3,98 cm (GSVS17, derece 2190). İkisi de EIGEN-6C4'ün ağsız 2,20 cm'sini geçmiyor.
Protokol: `PROTOKOL.md` (Ek 1: RTM kuralına, puanlardan önce yapılan düzeltme). Bakışlar: `BAKIS_KAYDI.md`. Teze dokunulmadı.

## GSVS17, ζ farklarının STD'si (cm, n = 222; 5 tohum, tek bakış)
| | SGG-UGM-2 + RTM (2020) | WHU-CASM-UGM2025, RTM'siz (2026) |
|---|---|---|
| Ağsız | 2,99 | 5,13 |
| Klasik nokta kütle | 2,38 | 4,40 |
| Laplace'sız eş | 2,30 | 4,42 |
| **PINN** | **2,26** | **3,98** |
| PINN - ağsız [%95, 50 km blok, 8 blok] | -0,73 [-0,97; -0,50] | -1,16 [-1,50; -0,84] |
| PINN - Laplace'sız | -0,04 [-0,10; 0,00] (eşik sağlanmadı) | -0,44 [-0,74; -0,09] |
| PINN - EIGEN-6C4 ağsız (2,20) | +0,06 [-0,79; +0,59] | +1,78 [+0,83; +2,82] |

## GPS/nivelman, N farklarının STD'si (cm)
| | SGG 194 | SGG 446 | WHU 194 | WHU 446 |
|---|---|---|---|---|
| Ağsız | 5,53 | 9,90 | 6,66 | 10,57 |
| Klasik | 5,82 | 11,35 | 7,78 | 17,53 |
| Laplace'sız eş | 5,27 | 9,82 | 6,21 | 10,49 |
| PINN | 5,23 | 9,80 | 5,96 | 10,26 |
| EIGEN-6C4 ağsız | 5,74 | 10,04 | 5,74 | 10,04 |

## Eğitim ve görülmemiş gravite hatası (mGal, yer / uçak; 0,1° blokların %20'si ayrık)
| | SGG eğitim | SGG görülmemiş | WHU eğitim | WHU görülmemiş |
|---|---|---|---|---|
| Ağsız | – | 5,51 / 2,54 | – | 15,16 / 3,06 |
| Klasik | 3,60 / 1,25 | 4,99 / 1,86 | 11,43 / 1,86 | 14,29 / 2,71 |
| Laplace'sız eş | 1,44 / 0,05 | 4,60 / 2,00 | 3,30 / 0,19 | 11,95 / 2,81 |
| PINN | 2,22 / 0,19 | 4,16 / 1,55 | 10,47 / 0,51 | 13,71 / 1,83 |

Eğitim hatası görülmemişten küçük: bir miktar aşırı uyum var; SGG'de Laplace cezası bunu azaltıyor. WHU'da karada Laplace'sız ağ görülmemiş veride PINN'den iyi (11,95'e 13,71), uçakta kötü.

## Model seçimi ve gravite uyumu
Havadan artık STD (mGal, RTM'li / RTM'siz): EIGEN-6C4 2,81 / 2,21 · SGG 2,82 / 2,22 · XGM2019e 3,79 / 3,23 · WHU 3,79 / 3,23. WHU karada XGM2019e tabanlı olduğu için ikisi aynı çıkıyor; XGM2019e ayrıca koşulmadı.
Yan bulgu: RTM kaldırılınca havadan uyum her modelde iyileşiyor, karasal uyum belirgin kötüleşiyor (EIGEN 5,06 -> 13,18).
Veri içeriği: hiçbirinde GSVS17 nivelmanı yok. SGG karada EGM2008 gravitesini kullanır (bölgenin NGS karasal gravitesini içerir); XGM2019e/WHU karada NGA gravite ızgarası ve topoğrafya kullanır. GRAV-D'nin XGM2019e/WHU ızgarasında olup olmadığı doğrulanmadı.

## Ayar
Her iki modelde de w_L = 1, T önseli 300 (30 km yerel ağlar, SOAP, 2000 adım). T önseli 300 denenen en büyük değerdir.

## Sınırlar
- GSVS17 bu projede çok kez bakıldı; tek hat, 8 blok.
- Laplace'sız eşin kendi ayarı ayrıca aranmadı (yalnız w_L = 0).
- WHU koşusu RTM'sizdir; RTM'li hali gravitede daha kötü olduğu için koşulmadı.

## Dosyalar
`kod/` (yollar `/home/user/yr` ve `/home/user/geoid-pinn` içindir) · `sonuc/` (puanlar, istasyon tahminleri, ayar taraması, model ağırlıkları).
