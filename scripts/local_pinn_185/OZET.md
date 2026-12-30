# PINN'i güçlendirme: sonuç (30 Aralık 2026)

Arazi modeli referans modelle çakışmayacak biçimde (18,5 km kesim) kuruldu, yerel PINN yeniden ayarlandı.
Ayarlar GSVS17 okunmadan seçildi; GSVS17'ye bir kez bakıldı. Teze dokunulmadı.

## 1. Jeoit: güçlendirme işe yaramadı
| GSVS17, cm (222 istasyon) | Resmî yükseklik | Remmer yüksekliği |
|---|---|---|
| Ağsız | 2,12 | 1,96 |
| Yeni PINN (5 tohum) | 2,12 | 2,05 |
| Laplace'sız eşi (5 tohum) | 2,12 | 2,01 |
| Klasik, aynı kuralla ayarlı | 2,19 | 2,06 |
| Tezdeki yerel PINN (tezin arazi modeli) | 1,65 | 2,05 |

Yeni PINN eksi ağsız: 0,00 cm (%95: -0,18 ile +0,11). Önceden yazılan ölçüt sağlanmadı.
640 GPS/nivelman noktasında: PINN 8,96, ağsız 9,02 (küçük ama sıfırdan ayrık fark), klasik 9,44.
Uyarı: daha önce 12 km ayarlı klasik çözüm bu noktalarda 8,82 vermişti; "klasikten iyi" denmemeli.

## 2. Görülmemiş gravite: PINN en iyi (doğrulandı)
Ayar seçiminde hiç kullanılmamış bölmeler, 3 bölmenin ortalaması, RMS hata (mGal).

| Çözüm | 0,1° blok: karasal | uçak | 0,25° blok: karasal | uçak |
|---|---|---|---|---|
| Ağsız | 4,13 | 1,92 | 4,20 | 1,93 |
| Klasik | 3,92 | 1,60 | 4,02 | 1,83 |
| Laplace'sız eşi | 3,83 | 1,63 | 4,05 | 1,85 |
| **Yeni PINN** | **3,60** | **1,53** | **3,92** | **1,81** |

Altı bölmenin altısında da PINN birinci. Ağlar her bölmede tek ağ tohumuyla eğitildi.
0,25° bloklarda (daha büyük boşluk) üstünlük küçülüyor.

## 3. Savunulabilecek iki cümle (İngilizce, teze eklenmedi)
> The local PINN predicts withheld gravity better than the tuned classical solution, the same network without the Laplace term, and the reference model with terrain alone, in all six data splits not used for tuning.

> With the terrain model used in this thesis, the local PINN reduces the GSVS17 standard deviation from 2.20 to 1.65 cm; part of this gain comes from compensating the spectral overlap between the terrain model and EIGEN-6C4, and it is not significant relative to a terrain model cut at degree 2190.

## 4. Jürinin sorabileceği en zor soru
"Arazi modeli düzgün kurulunca PINN jeoitte yine kazanıyor mu?" Cevap: hayır, ikisi de 2,1 cm; üstünlüğü gravite kestiriminde.

Dosyalar: `PROTOKOL.md`, `puan_gsvs17.csv`, `farklar_gsvs17.csv`, `puan_gpsnivelman.csv`, `gravite_yeni_bolmeler.csv`, `kod/`, `tahminler/`.
