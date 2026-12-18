# Portföy Matematiği: Markowitz–Merton

Markowitz (1952) ortalama–varyans modeli ve Merton (1972) analitik etkin sınırıyla çalışan, tarayıcıda çalışan bir portföy hesaplayıcı. Borsa İstanbul hisseleri, altın, gümüş, petrol, döviz ve kripto (hepsi TL cinsinden).

**Canlı sayfa:** GitHub Pages adresi (Ayarlar → Pages)

Pamukkale Üniversitesi Matematik Bölümü'nün düzenlediği, Prof. Dr. Umut Uyar'ın sunduğu *"Soyut Denklemlerden Finansal Kararlara: Matematik Ne İşe Yarar?"* seminerinden (7 Aralık 2026) esinlenilmiştir.

## Ne yapar?
1. **Veri ve formüller:** μ (ortalama getiri), σ (risk), ρ (korelasyon)
2. **Etkin sınır:** Merton'un kapalı form hiperbolü, açığa satışsız gerçek sınır, iki sınır arasındaki alan (integral)
3. **Paramı nasıl dağıtırım?:** Yatırım tutarını varlıklara TL ve adet olarak dağıtır (Maks Sharpe / en düşük risk / hedef getiri)
4. **Geriye dönük test:** Model sadece geçmişi görerek karar verir, sonraki günlerde sınanır. Tahmin edilen ve gerçekleşen risk/getiri karşılaştırılır.
5. **Elde tutma süresi:** 5, 20, 40, 60, 120, 142, 180 günlük yeniden dengeleme sürelerini karşılaştırır

## Formüller
| | |
|---|---|
| Getiri | r_t = (P_t − P_{t−1}) / P_{t−1} |
| Ortalama, varyans | μ_i = (1/T) Σ r_it, σ_i² = 1/(T−1) Σ (r_it − μ_i)² |
| Korelasyon | ρ_ij = σ_ij / (σ_i σ_j) |
| Portföy | E(R_p) = wᵀμ, σ_p² = wᵀΣw |
| Markowitz | min ½wᵀΣw, koşullar: wᵀμ = μ_p, wᵀ1 = 1 |
| Lagrange | L = ½wᵀΣw − λ(wᵀμ − μ_p) − γ(wᵀ1 − 1) |
| Merton | A = 1ᵀΣ⁻¹μ, B = μᵀΣ⁻¹μ, C = 1ᵀΣ⁻¹1, D = BC − A², σ_p² = (Cμ_p² − 2Aμ_p + B)/D |

Açığa satışsız problem (0 ≤ w ≤ w_max, Σw = 1), hızlandırılmış izdüşümlü gradyan (FISTA) ile çözülür. Sonuçlar Python/SciPy referansıyla 10⁻⁶ hassasiyetle karşılaştırılmıştır.

## Yapı
```
index.html                           arayüz
portfoy.js                           bütün matematik (bağımlılıksız)
fiyatlar.json                        günlük TL fiyatları
veri_guncelle.py                     Yahoo Finance'ten veriyi çeker
.github/workflows/veri-guncelle.yml  her iş günü 18:37'de veriyi günceller
```

## Siteye gömme (WordPress)
Sayfaya bir **Özel HTML** bloğu ekleyip `wordpress-gomme.html` dosyasındaki kodu yapıştırın.

## Uyarı
Bu bir hesaplama ve öğrenme aracıdır, yatırım tavsiyesi değildir. Geçmiş getiriler geleceği garanti etmez.

## Kaynaklar
- Markowitz, H. (1952). Portfolio selection. *Journal of Finance*, 7(1), 77–91.
- Merton, R. C. (1972). An analytic derivation of the efficient portfolio frontier. *JFQA*, 7(4), 1851–1872.
- Aygören, H., Uyar, U. ve Kelten, G. S. (2022). A proposal for measuring efficiency losses of asset management companies: Frontier-based approach. *Borsa İstanbul Review*, 22(5), 925–938.

Geliştiren: [Kamil Sarıkaya](https://www.kamilsarikaya.com)
