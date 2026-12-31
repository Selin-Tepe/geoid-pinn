# İkinci bölge protokolü: Auvergne (sonuçlardan ÖNCE yazıldı, 2026-12-28 18:57 UTC)

**Soru.** Colorado'da görülen sıralama, başka bir bölgede de çıkıyor mu?

**Veri** (ISG "Auvergne test", H. Duquenne, IGN, sürüm 4; kayıtsız indirme):
- Gravite: GRAVI_V3.PTS, BGI, 244 009 kara noktası, 43-49 K, 1 B - 7 D, IGSN71, belirtilen doğruluk 0,25-0,75 mGal. Havadan veri YOK.
- Kontrol: GPS_LEV.PTS, 75 nokta, 45-47 K, 1,5-4,5 D. Elipsoidal yükseklik RGF93/ETRS89, normal yükseklik NGF-IGN69.
  zeta_gozlem = h - H_normal (Colorado'daki gibi zeta ile karşılaştırılır).
  Belirtilen doğruluk yaklaşık h için 2-3 cm, nivelman için 2 cm (Colorado GSVS17: 1,2-1,5 cm).
- Arazi: H_msl_cgiar_v3 (SRTM 3", CIAT koşulları: yeniden dağıtılamaz, depoya ve proje klasörüne kopyalanmaz).
- Referans model: EIGEN-6C4 (gel-git: tide-free). GNSS tide-free kabul edilir; NGF-IGN69'un gel-git sistemi belirsiz,
  dönüşüm uygulanmaz. NGF-IGN69'da bilinen kuzey-güney sistematik eğim vardır; bu yüzden ikincil ölçü olarak eğim giderilmiş STD de verilir.

**Donmuş ayarlar** (Colorado'dan aynen; Auvergne'de hiçbir ayar seçimi yok, GNSS/nivelman ayar için kullanılmaz):
| | derece 1080 | derece 2190 |
|---|---|---|
| RTM yoğunluk / pencere | 2400 / 10' | 2400 / 7,5' |
| Gravite | 0,05 derece hücre ortalaması, aynı aykırı değer kuralı, aynı atmosfer düzeltmesi | aynı |
| Harmonik kesin çözüm (A) | kaynak 0,1 derece, pay 0,3 derece, derinlik 5 km, sırt 0,1 | aynı |
| Harmonik ağ (C) | MLP 4x128, Fourier 16, lr 1e-3, 3000 adım, 3 tohum | çalıştırılmaz |
| PINN | FINAL_A1080: sigma 4, w_L 10, w_T 0,01, 3000 adım, tüm veri, 3 tohum | FINAL_EA: MLP + 2 arazi kanalı, w_L 1000, w_T 1, 3000 adım, 3 tohum |
| DDN | PINN ile aynı, w_L = 0 | aynı |

**Zorunlu uyarlamalar** (puanlamadan önce belirlendi): anket kimliği olmadığından karasal veriye tek ofset; havadan veri yok;
RTM ve kaynak derinliğinde jeoit yüksekliği sabiti -18 m yerine +50 m; DEM deniz alanında 0;
yüksek enlemde derece 2190 sentezi için ölçeklenmiş Legendre özyinelemesi (eski kodla aynı sonucu verdiği ayrıca denetlenir).
Eğitim bölgesi gravite verisinin tamamı (43-49 K, 1 B - 7 D).

**Ölçü.** 75 noktada zeta_tahmin - zeta_gozlem farkının ortalaması çıkarılmış STD'si (cm). İkincil: 4 parametreli yüzey giderildikten sonra STD.
Fark güven aralıkları: eşli blok bootstrap (50 km blok, 10 000 tekrar, %95). Tohumlu modellerde her tohumun STD'sinin ortalaması.

**Başarı ölçütleri** (derece 1080; her biri ayrı raporlanır):
1. Klasik harmonik çözüm ağsız tabanı iyileştirir (A < taban).
2. Laplace'ı yapısı gereği sağlayan ağ, yumuşak cezalı PINN'den iyidir (C < PINN).
3. Harmonik ağ klasik çözümü geçmez (C - A aralığı sıfırı içerir ya da A daha iyi).
4. PINN ağsız tabanı iyileştirir (PINN < taban).
Derece 2190: 5. PINN ağsız tabandan ayrışmaz (aralık sıfırı içerir).
Aralık sıfırı içerirse "bu bölgede ayırt edilemiyor" denir (doğrulandı da çürütüldü de denmez; 3 ve 5 için bu, Colorado ile uyumlu sayılır).
Aralık Colorado'nun tersi yönde sıfırı dışlarsa "tersi çıktı" denir.

**Kapalı döngü (GNSS gözlemi kullanılmaz; kontrol noktaları gürültülü olduğu için ikinci, gürültüsüz sınama).**
Gerçek = EIGEN-6C4 1081-2190 bandı; gerçek gravite konumlarında yapay gözlem; hata 75 noktanın KONUMLARINDA ve hedef alanda (45-47 K, 1,5-4,5 D)
0,15 derecelik ızgarada ölçülür. Modeller A, C, PINN, DDN.

**Puanlama.** Her donmuş yapılandırma GNSS/nivelmanda bir kez puanlanır; hata düzeltmesi yüzünden yeniden puanlama olursa raporda yazılır.
Süre yeterse ek (ayrıca yazılmadan başlanmaz): seyrek veri (2000 karasal nokta).

## Ek: seyrek veri (2026-12-28 19:18 UTC, GNSS/nivelmanda hiçbir puanlama yapılmadan önce yazıldı)

Colorado'daki "az veride PINN'in faydası kararlılık" bulgusunun sınaması. Derece 2190, 2000 rastgele karasal nokta, tohum 0-4,
PINN ve DDN aynı alt kümeyi görür. Ayar Colorado FINAL_SPARSE ile aynı: 1,5 derece blok ayırma + erken durdurma
(en çok 6000 adım, her 20 adımda doğrulama, en az 2000, sabır 50), diğerleri 2190 ayarı.
**Fark:** Colorado'da havadan veri tam kalıyordu, Auvergne'de havadan veri yok; 2000 nokta burada çok daha zor bir durumdur.
Bu yüzden sonuç "tekrar" değil, keşif amaçlı sınama olarak yazılır.
Ölçüt: tohumlar arası STD yayılımı DDN'de PINN'den büyük VE PINN ortalaması DDN'den küçükse "aynı yönde"; tersi ise "tersi".

## Ek 2: temizlenmiş gravite + 400 km süzgeçli klasik düzeltme (2026-12-28 19:32 UTC)
Yazıldığı anda Auvergne GNSS/nivelmanında HİÇBİR model puanlanmamış, gözlenen zeta hiç okunmamıştır (puanla.py hiç çalışmadı).
Tarif Colorado'daki gravite_deneyi'nden (PROTOKOL.md, kod/) ayar değiştirilmeden alınır; taban derece 2190 (EIGEN-6C4 + RTM 7,5').

- Temizlik: T1 tekrar, T2 |H-DEM| > 100 m, T3 artık - k(H-DEM) (k Auvergne gravitesinden, aynı yöntemle), T4 tekil kaba hata;
  önceki aykırılar dışarıda. **T5 anket kayması ATLANIR** (dosyada anket kimliği yok). Uçak verisi ve hat kayması yok.
- Klasik çözüm: iki ölçekli nokta kütle (derinlik 3 km / aralık 0,1 derece / lambda 1 ve derinlik 60 km / 0,2 derece / lambda 10), tek ortak ofset.
- Süzgeç: düzeltmeden 400 km'den uzun dalga boyları çıkarılır (0,8-1,2 lambda_c geçişi, yansıtmalı dolgu).
  Tek uyarlama: süzgeç ızgarasının yüksekliği 2200 m yerine 600 m (bölgenin istasyon yüksekliği düzeyi).
- Adaylar, her biri bir kez: K1 ham veri + 400 km; **K2 temiz veri + 400 km (ana aday)**; K3 temiz veri, süzgeçsiz. PINN tekrarlanmaz.
- **Başarı (Colorado ile aynı):** K2 - taban <= -0,10 cm VE 50 km blok bootstrap %95 aralığının üst ucu < 0. Aksi hâlde "tabanı geçmedi".

## Not: puanlamadan önce görülenler (2026-12-28 19:46 UTC, gözlenen zeta hâlâ okunmadı)
- Puanlama kodu SAHTE gözlemle denendi (derece 2190 taban + 3 cm gürültü). Bu, modellerin 2190 tabanından ne kadar ayrıldığını gösterdi
  (A ve C derece 1080'de tabandan büyük bir eğimle ayrılıyor). Hiçbir ayar, aday ya da ölçüt değiştirilmedi.
- Kapalı döngüde A'nın hatası (3,62 cm) sinyalden (3,55) küçük çıkmadı. Tanı (kod/tani_kapali.py, yalnız yapay veri): hata neredeyse
  tamamen bölgesel eğim (düzlem giderilince 1,19 cm); yapay uçak verisi eklenince 0,85 cm. Yani çözücü doğru çalışıyor, eksik olan
  havadan gravite. Puanlanan ayar yine de dondurulmuş ayardır; tanı ayar seçmek için kullanılmadı.
- Derece 1080 modellerinin ve temizlik adaylarının hepsi hazır; bunlar şimdi, 2190 ağları ile seyrek koşular bitince puanlanır.

## Ek 3: farkın nedeni havadan gravite mi? (2026-12-28 19:46 UTC; Auvergne derece 1080 ve temizlik puanları GÖRÜLDÜKTEN sonra yazıldı)
Auvergne'de klasik çözüm tabanı bozdu (4,67 -> 6,95). Açıklama önerisi: yalnız karasal anomaliyle uzun dalga (bölgesel eğim) belirsiz kalıyor.
Sınama Colorado'da, aynı donmuş harmonik kesin çözüm (A, derece 1080), tek değişiklik uçak verisinin çıkarılması:
1. Kapalı döngü (GSVS17 gözlemi yok): uçaklı ve uçaksız A.
2. GSVS17'de TEK yeni bakış: uçaksız A (uçaklı A'nın kayıtlı değeri 2,77; yeniden hesaplanması yalnız denetimdir).
Öngörü: uçaksız hata uçaklıdan en az 1 cm büyük. Tutarsa "açıklamayla uyumlu", tutmazsa "neden bu değil" yazılır.

## Ek 4: ofset hatasının düzeltilmesi, K1d ve K2d (2026-12-28 21:51 UTC)
Yazıldığı anda bilinen: Auvergne'deki BÜTÜN eski puanlar (taban 3,68; K1 3,59; K2 3,52; K3 4,46) ve Colorado'nun yeni sonucu (K1d 1,78; K2d 1,58; taban 2,20).
Düzeltilmiş çözüm henüz hesaplanmadı ve puanlanmadı. Auvergne kontrol noktaları artık hiç görülmemiş bir test değildir.

- **Hata doğrulandı** (kod/temiz_ofset.py check): eski kodda kestirilen ofset ham veride 6e-10, temiz veride 3e-10 mGal, yani fiilen sıfır. Eski K1 ve K2 birebir yeniden üretildi.
- **Etkilenen:** yalnız K1 (3,59), K2 (3,52), K3 (4,46).
- **Etkilenmeyen:** derece 1080 ve 2190 tablolarının tamamı, kapalı döngü, seyrek veri ve uçaksız Colorado. Bunların klasik çözümü ayrı koddur (kos.py, katki_exp2.py):
  ofset sütunu 1, cezası fiilen yok; kestirilen ofset 1080'de -0,97, 2190'da -0,23 mGal. Ağlarda ofset ayrı bir parametredir.
- **Düzeltme:** ofset sütunu 1, cezasız. Kaynaklar, lambda, 400 km süzgeç, temizlik ve taban aynı.
- **Farklılık:** Colorado'da büyük anket başına bir ofset var ve ofset uçak verisine göre belirleniyor. Auvergne'de anket kimliği ve uçak verisi yok; TEK ortak ofset var.
  Bu yüzden sınama, Colorado'daki tarifin tam tekrarı değildir.
- **Adaylar, birer kez:** K1d (ham, ofset, 400 km), K2d (temiz, ofset, 400 km). K3d (temiz, ofset, süzgeçsiz) yalnız eski K3'ün düzeltmesi olarak verilir.
- **Tahmin:** hücre ortalaması artıklar zaten sıfıra yakın (-0,06 ve +0,02 mGal) ve tek ofset ancak çok uzun dalga üretir, onu da süzgeç siler. K1d ile K1, K2d ile K2 arasındaki
  fark 0,10 cm'den küçük olur ve ölçüt SAĞLANMAZ.
- **Ölçüt (K1d ve K2d ayrı ayrı):** tabana fark <= -0,10 cm VE 50 km blok bootstrap %95 üst ucu < 0. Aksi hâlde "tabanı geçmedi".
