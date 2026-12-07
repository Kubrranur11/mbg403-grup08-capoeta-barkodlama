# Veri sözlüğü — Grup 8 (Capoeta COI barkodlama)
Koordinat sistemi: enlem/boylam ondalık derece (WGS84). Uzaklıklar: substitüsyon/site (K2P = Kimura 2 parametre; ACGT dışı bazlar ikili silmeyle atlanır).

## data/raw/ (DEĞİŞTİRİLMEZ)
| Dosya | İçerik | Kaynak / tarih |
|---|---|---|
| bold_result.tsv | BOLD Public Data Portal, *Capoeta*, 634 kayıt (tümü COI-5P) | boldsystems.org — sorgu/indirme tarihini buraya yazın |
| ncbi_capoeta_ham_2026-12-04.fasta / .gb | NCBI Nucleotide, `Capoeta[Organism] AND (COI OR COX1)`, 415 kayıt | NCBI, 04.12.2026 |
| ncbi_outgroup_luciobarbus.gb | Dış grup *Luciobarbus*, 413 kayıt (3 tür temsilcisi kullanıldı) | NCBI |

## data/processed/birlesik_capoeta_temiz.csv (567 satır; 1 satır = 1 dizi)
| Sütun | Anlamı |
|---|---|
| kaynak | NCBI veya BOLD |
| kayit_id | Kayıt numarası (NCBI: sürümlü erişim no; BOLD: Process ID) — benzersiz |
| bold_id | NCBI kaydının bağlı olduğu BOLD Process ID (varsa) |
| ncbi_acc | GenBank erişim no (sürümsüz; varsa) |
| tur | Veritabanındaki tür adı (alt tür dahil olabilir) |
| ulke | Ülke ("Turkey" / "Turkiye" yazımı iki ayrı geçer; analizlerde "Turkey") |
| enlem, boylam | Örnekleme koordinatı (yalnızca 221 kayıtta var) |
| uzunluk | Dizi uzunluğu (bp) |
| dizi | Ham nükleotit dizisi (hizasız) |

## data/processed/
- `hizali_duzeltilmis.fasta` — **analizlerin kullandığı hizalama**: 419 dizi (416 *Capoeta* + 3 *Luciobarbus*) × 510 bp, boşluksuz, okuma çerçevesi korunmuş. Başlık: `KAYITNO__KAYNAK__Cins_tur` (dış grupta KAYNAK = OUTGROUP).
- `hizali_kirpilmis_ESKI.fasta`, `k2p_ESKI.csv` — eski (hatalı) sürüm; yalnızca karşılaştırma içindir.

## results/
| Dosya | Sütunlar |
|---|---|
| filtre_akis_tablosu.csv | Grup, Adim, Kalan, Elenen, Aciklama |
| k2p_uzaklik_matrisi.csv, p_uzaklik_matrisi.csv | 419×419; satır/sütun = hizalama başlığı |
| barkod_boslugu_tablosu.csv | Tur (alt türler cins+tür adına katıldı), Ornek_Sayisi, Max_Tur_Ici_K2P, Min_Turler_Arasi_K2P, En_Yakin_Tur, Barkod_Boslugu_Var_Mi (min tür arası > max tür içi), Dogru_NN / Belirsiz_NN / Yanlis_NN (en yakın komşusu aynı tür / eşit uzaklıkta başka tür de var / başka tür daha yakın) |
| tur_arasi_min_k2p.csv | Tür çiftleri arasındaki en küçük K2P |
| supheli_kayitlar_hata_avi.csv | Kayıt, etiketli tür, tür içi en yakın K2P, en yakın başka tür/kayıt/K2P, durum ("Yanlış" = başka tür daha yakın; "Belirsiz" = başka türle aynı haplotip/eşit) |
| nj_k2p_1000boot_koklu.nwk | NJ (K2P), 1000 bootstrap (iç düğüm etiketi = %), *Luciobarbus* ile köklü |
| monofiletiklik_tablosu_NJ.csv | Tür, Ornek, Monofiletik, Bootstrap_destek (türün tek başına küme olma sıklığı %), kümedeki yabancı diziler |
| duzeltilen_diziler.csv, hizalamaya_eklenen_kayitlar.csv, hizalamaya_girmeyen_kayitlar.csv | Düzeltme günlüğü (bkz. DUZELTMELER.md) |
| ornekleme_noktalari.csv, ornekleme_haritasi.html/.png, koordinat_supheli.csv | Harita |
| blast_icin_supheli_diziler.fasta | "Yanlış" durumundaki 13 dizi — NCBI BLAST'a yapıştırmak için |
