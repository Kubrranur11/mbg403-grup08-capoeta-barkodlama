# ML ağacını yeniden kurma (Colab)  —  burada çalıştırılamadı, sizin yapmanız gerekiyor

Eski ML ağacı (`ml_iqtree_1000boot_rooted.nwk`) bozuk 7 dizi ve eski 337'lik veriyle kuruldu; **geçersiz sayın**.
`data/processed/hizali_duzeltilmis.fasta` (419 dizi) ile yeniden kurun:

```
!apt-get -qq install -y iqtree
!which iqtree iqtree2 || true
# Hangi komut varsa onu kullanın (iqtree veya iqtree2):
!iqtree -s hizali_duzeltilmis.fasta -m MFP -bb 1000 -nt AUTO -pre ml_v2 \
  -o MW564480.1__OUTGROUP__Luciobarbus_mursa,KY249561.1__OUTGROUP__Luciobarbus_barbulus,KJ554080.1__OUTGROUP__Luciobarbus_graellsii
```
- `-bb 1000` = ultra-hızlı bootstrap (UFBoot); >= 95 güvenilir sayılır. Klasik bootstrap isterseniz `-b 100` (yavaş).
- "identical sequences" uyarısı normaldir (birebir aynı diziler tek temsilciye indirgenip sonra geri eklenir).
- Çıktı: `ml_v2.treefile` (destekli ağaç), `ml_v2.iqtree` (seçilen model ve rapor). Modeli ve sürümü rapora yazın.
- Sonra: `python notebooks/06_ml_monofiletiklik.py ml_v2.treefile` -> `results/NJ_ML_karsilastirma.csv`
  ("NJ ve ML nerede farklı?" sorusunun tablosu). Ağacı iTOL'a (itol.embl.de) yükleyip türe göre renklendirin.
