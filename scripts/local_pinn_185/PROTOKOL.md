# Uyumlu arazi modeliyle (RTM 18,5 km kesim) yerel PINN'i güçlendirme: protokol
Yazıldı: 30 Aralık 2026, bu çalışmanın hiçbir sürümü eğitilmeden ve GSVS17'de puanlanmadan önce.

## Soru
EIGEN-6C4 2190 ile çakışmayan arazi modelinde, yerel PINN yeniden ayarlanır ve güçlendirilirse ağsız çözümü (2,12 cm) anlamlı geçer mi?

## Veri
`inceleme/v9_betikler/rtm2.py` ile aynı kurulum: 2400 kg/m3, referans yüzeyi 18,5 km'de (360/2190) keskin kesilmiş. Kesim kuramdan gelir, ayar değildir. Aykırı işaretleri tezdekiyle aynı.

## Seçim (GSVS17 okunmadan)
- Puan: 0,1 derece blokların %20'si ayrık, iki ayrı bölme (tohum 0 ve 1). Her bölmede karasal ve uçak görülmemiş hatasının ağsıza oranlarının ortalaması; puan iki bölmenin ortalaması.
- Taban ayar: tezin yerel PINN'i (ağ aralığı 30 km, frekans 1,5, w_L 1, w_T 300, w_d 10, 2000 adım).
- 1. tur, tek tek değişiklik: w_T {30, 100, 1000}; w_L {0,3, 10}; uçak ağırlığı w_d {1, 3}; Huber kaybı (eşik 1 ölçek); anket kayması önseli (w_off 1); ağ aralığı 15 km; frekans 3; 4000 adım.
- 2. tur: 1. turda tabanı en az %0,5 iyileştiren değişikliklerin birleşimleri.
- Seçilen: puanı en küçük olan. %0,5 içindeki adaylar arasında "KARIŞIK" yapay dünyada ζ hatası en küçük olan.
- Laplace'sız eş (DDN): aynı tasarım, w_L = 0, w_T {3, 30, 100, 300, 1000} içinden aynı puanla. Klasik nokta kütle: derinlik, uçak ağırlığı, ceza aynı puanla seçilir.

## GSVS17 (tek bakış, ayarlar dondurulduktan sonra)
PINN ve DDN 5'er tohum.
- Birincil ölçüt: yeni PINN eksi ağsız (uyumlu RTM, 2,12) en fazla -0,15 cm VE 50 km blok bootstrap %95 üst ucu < 0.
- İkincil: DDN'ye, klasiğe, tezin donmuş ayarlı PINN'ine (2,13) ve 640 GPS/nivelman noktasına göre.
- Sonuç ne çıkarsa raporlanır; puandan sonra ayar değiştirilmez. Değiştirilirse ikinci bakış olarak ayrıca yazılır.

## Uyarı
GSVS17'ye projede çok kez bakıldı; uyumlu RTM sonuçları (2,12 / 2,13) da görülerek başlanıyor. Bu bağımsız bir sınama değildir.

## Ek 1 (30 Aralık, 1. turdan sonra, GSVS17 okunmadan)
1. turda tabanı %0,5'ten fazla iyileştirenler: w_T 1000 (-%3,3) ve Huber (-%1,5). w_T ızgaranın ucunda ve 4000 adım kötüleştirdiği için 2. tura w_T 3000 / 10000 ve 1000 adım da eklendi.
DDN taraması: w_T {30, 100, 300, 1000, 3000}, Huber'li ve Hubersiz.

## Ek 2: dondurulan ayar (16:16 UTC; hiçbir sürüm GSVS17'de puanlanmadan önce)
PINN: ağ aralığı 30 km, frekans 1,5, w_L 1, w_T 1000, Huber eşiği 1, w_d 10, 2000 adım.
Görülmemiş gravite puanı 0,8323 (taban ayar 0,8628). %0,5 içindeki tek rakip w_T 1000 Hubersiz (0,8344); yapay veride ayrım yok (3,2905 / 3,2910 cm), seçim değişmedi.
Klasik: derinlik 5 km, uçak ağırlığı 30, ceza 1 (puan 0,8973).
DDN: aynı tasarım, w_L 0, Huber 1. w_T 10000 (0,8889) ızgaranın ucunda olduğu için 30000 de deneniyor; küçük puanlı olan alınır.
İkincil karşılaştırma için tezin donmuş ayarlı PINN'i (w_T 300, Hubersiz) de 5 tohum eğitilir.
DDN sonucu: w_T 30000 puanı w_T 10000'den küçük değil (0,8893 / 0,8889); DDN için w_T 10000, Huber 1 donduruldu (puandan önce).

## Sonuç (GSVS17, tek bakış): birincil ölçüt SAĞLANMADI
Yeni PINN 2,121 cm, ağsız 2,117 cm; fark 0,00 [-0,18; +0,11].

## Ek 3: gravite kestiriminin doğrulanması (çalıştırılmadan önce yazıldı)
Ayar seçimi 0,1 derece tohum 0 ve 1 bölmelerinde yapıldı; oradaki üstünlük seçim yanlılığı taşır. Dondurulmuş ayarlar hiç kullanılmamış bölmelerde sınanır:
0,1 derece blok, tohum 2, 3, 4; ayrıca daha büyük 0,25 derece blok, tohum 2, 3, 4. Ağlar 1'er ağ tohumu; yeni PINN, DDN, klasik, ağsız.
Ölçüt: yeni PINN'in puanı her bölmede DDN'den, klasikten ve ağsızdan küçükse "görülmemiş graviteyi en iyi PINN kestiriyor" denir.

## Ek 3 sonucu: ölçüt sağlandı
Yeni PINN, altı kullanılmamış bölmenin altısında da DDN'den, klasikten ve ağsızdan iyi.
