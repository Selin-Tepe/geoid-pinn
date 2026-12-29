# Yeni referans modelle yerel ağlı PINN (protokol; yeni modellerle hiçbir hesap yapılmadan ÖNCE, 29 December 2026 08:50 UTC)

**Hedef:** 2 cm'nin altı; aşırı öğrenme olmasın.
**Bilinen:** EIGEN-6C4 + RTM ağsız 2,20 cm (GSVS17). Önceki taramada (katki_29aralik/yontemler) GECO + RTM 3,05 puanlandı; SGG-UGM-2, EGM2008, XGM2019e için yalnız gravite uyumu hesaplandı (havadan artık STD, mGal: EIGEN 2,81 · SGG 2,82 · EGM2008 2,85 · XGM2019e 3,79, RTM'siz 3,23), GSVS17'de puanlanmadılar.

## Model seçimi (GSVS17 kullanılmaz)
- Adaylar: ICGEM'deki, EIGEN-6C4'ten (2014) yeni, derecesi >= 2159 statik birleşik modeller: XGM2019e_2159 (2019), SGG-UGM-2 (2020), WHU-CASM-UGM2025_2159 (2026). GECO (2015, yalnız EGM2008 + GOCE) daha önce puanlandığı için yeni aday değil.
- Her model için RTM'li (2400 kg/m3, 7,5') ve RTM'siz artıktan havadan STD'si küçük olanı kullanılır (yüksek dereceleri topoğrafyadan gelen modellerde RTM çift sayım yapar).
- **Birinci model:** adaylar içinde havadan gravite artığı STD'si en küçük olan.
- **İkinci model:** en yeni yayımlanan (WHU-CASM-UGM2025); birinciyle aynıysa havadan uyumda ikinci sıradaki.

## Ayar (her model için ayrı, GSVS17 okunmadan)
Ağ ve eğitim: pinn_yerel_ag/kod/fb.py (30 km yerel ağlar, SOAP 0,02, frekans 1,5, w_d 10, 2000 adım, anket kaymaları). Izgara: Laplace ağırlığı {1, 10} x T önseli {3, 30, 300}. Puan: 0,1° blokların %20'si ayrık (tohum 0), (yer RMS/ağsız + uçak RMS/ağsız)/2.
Kural: en iyiye %1 içindeki ayarlar arasında en büyük T önseli (gravitenin bağlamadığı uzun dalgada en tutucu olan), sonra küçük puan.

## GSVS17 (her model tek bakış)
Yan yana: ağsız, PINN (5 tohum), Laplace'sız eş (w_L=0, 5 tohum), klasik nokta kütle (classic.py ayarı: 5 km, w_uçak 10, ceza 0,1). Ölçü: farkların ortalaması çıkarılmış STD'si (tek koşuların ortalaması; tohum ortalaması ayrı satır). 50 km blok bootstrap %95.
**Başarı:** "2 cm altı" = PINN STD < 2,00 cm. "PINN işe yarıyor" = PINN - kendi ağsızı <= -0,10 cm ve %95 üst ucu < 0. "Laplace işe yarıyor" = PINN - eşi için aynı kural. Ardından 194 ve 446 GPS/nivelman noktası (aynı seçimle).
İki modelin ikisi de raporlanır; GSVS17'ye bakarak "en iyi model" seçilmez.

## Ek 1 (29 December 2026 09:05 UTC; GSVS17'de hiçbir yeni model puanlanmadan ÖNCE): kurala bir düzeltme
Havadan artık STD (mGal; `sonuc/model_gravite_uyumu.csv`): EIGEN RTM'li 2,81 · SGG 2,82 / RTM'siz 2,22 · XGM 3,79 / 3,23 · WHU 3,79 / 3,23.
"RTM'li ve RTM'sizden havadan küçük olanı" kuralı SGG için RTM'sizi seçerdi. Ama denetim, EIGEN-6C4'te de RTM kaldırılınca havadan STD'nin 2,81 -> 2,21'e indiğini gösterdi: bu ölçüt modeli değil RTM'yi ölçüyor ve karasal veriyle ters düşüyor (karasal 5,06 -> 13,18). Kuralın amacı yalnız yüksek dereceleri topoğrafyadan gelen modellerde çift sayımı önlemekti. Bu yüzden:
- **Birinci model: SGG-UGM-2 + RTM** (EIGEN-6C4 ile aynı işlem). Model seçimi değişmiyor (iki durumda da SGG en küçük).
- **İkinci model: WHU-CASM-UGM2025_2159, RTM'siz** (en yeni; kural yazıldığı gibi). Karada XGM2019e tabanlıdır, sonuçları XGM2019e'ninkiyle pratikte aynı.
- SGG RTM'siz koşulmaz ve puanlanmaz.
