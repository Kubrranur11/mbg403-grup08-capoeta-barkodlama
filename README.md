# Grup 8 — DNA barkodlama: COI ile Anadolu'daki *Capoeta* türlerinin ayrımı
MBG403 Biyoinformatik · 2026–2027 Güz · Üyeler: Kağan Girgin, Batuhan Konya, Ayaz Bekteş, Kübra Nur Menekşe, Dilan Dal
**Roller (ilk toplantıda dağıttığınız gibi yazın):** A Veri birleştirme: ? · B Çeviri/kalite: ? · C MSA/uzaklık: ? · D Barkod boşluğu/filogeni: ? · E Hata avı/harita: ?

## Nasıl çalıştırılır (depo kökünden; yalnızca numpy, pandas, matplotlib gerekir)
```
python notebooks/01_filtre_akisi.py
python notebooks/02_hizalama_duzelt_ve_uzaklik.py
python notebooks/03_nj_bootstrap_monofiletiklik.py 1000     # ~1-2 dk
python notebooks/04_harita.py
# ML: notebooks/05_ML_IQTREE_Colab.md  sonra  python notebooks/06_ml_monofiletiklik.py ml_v2.treefile
```
Önce `ILERLEME_NOTU_2026-12-06.md`, `DUZELTMELER.md` ve `VERI_SOZLUGU.md` dosyalarını okuyun.
Yazılım: Python 3.13, numpy, pandas, matplotlib (sürümlerini `pip list` ile rapora yazın); IQ-TREE sürümünü ML çalıştırınca ekleyin. Hizalama: ham diziler k-mer kaymasıyla ortak pencereye yerleştirildi (MAFFT gerekmedi; isterseniz MAFFT ile doğrulayın).

## Bu depoda henüz YAPILMAYANLAR
ML ağacı (IQ-TREE), BLAST kontrolü, iTOL görseli, biyolojik yorum ve rapor/sunum. Kodun hiçbir bölümünü anlamadan teslim etmeyin: her üye her adımı açıklayabilmeli.
