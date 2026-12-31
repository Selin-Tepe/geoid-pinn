# Ek sınamalar: protokol (31 Aralık 2026, hiçbiri çalıştırılmadan önce yazıldı)

Amaç: tezin bulgularını GSVS17'den bağımsız olarak sınamak. Bu koşuların hiçbiri GSVS17 ölçümünü okumaz.

## A. Görülmemiş gravite, tezdeki arazi modeliyle
- Bölmeler: 0,1° blok tohum 2, 3, 4 ve 0,25° blok tohum 2, 3, 4 (%20 ayrık). Tezdeki PINN'in ayar seçimi yalnız 0,1° tohum 0'ı kullandı.
- Modeller: ağsız; klasik (tezdeki ayar: aralık 0,05°, derinlik 5 km, uçak ağırlığı 10, mu 0,3, sırt 0,3); yerel PINN (donmuş ayar, w_T 300);
  yerel DDN (w_L = 0, w_T ayrı seçilir).
- DDN ayarı: 0,1° tohum 0 bölmesinde w_T {3, 30, 100, 300, 1000, 3000, 10000} ve frekans 3 (w_T 300). En küçük puan.
- Puan: karasal ve uçak görülmemiş RMS hatasının ağsıza oranlarının ortalaması. Bölme başına 1 ağ tohumu.
- Ölçüt: "PINN görülmemiş graviteyi en iyi kestiriyor" ancak altı bölmenin altısında da DDN, klasik ve ağsızdan küçükse denir.
- İki arazi modeli aynı bölmelerde, aynı gözlemler için mGal hatasıyla karşılaştırılır (keskin kesim sonuçları 30 Aralık'ta aynı bölmelerde üretildi).

## B. Ağ tasarımı ve optimize edici (ablasyon)
- 0,1° tohum 2, 3, 4; tezdeki arazi modeli; diğer ayarlar donmuş PINN ile aynı.
- B1: yerel ağlar + Adam (öğrenme oranı {1e-2, 3e-3}, tohum 0 bölmesinde seçilir).
- B2: yerel olmayan ağ (düğüm aralığı 800 km, genişlik 128) + SOAP (frekans {1,5; 10; 40}, tohum 0 bölmesinde seçilir).
- Hangi sonuç çıkarsa raporlanır.
