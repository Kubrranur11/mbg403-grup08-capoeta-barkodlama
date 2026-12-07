# Grup 8 — Ara Kontrol İlerleme Notu (06.12.2026)
**Konu:** DNA barkodlama: COI ile *Capoeta* türlerinin ayrımı · **Üyeler:** Kağan Girgin, Batuhan Konya, Ayaz Bekteş, Kübra Nur Menekşe, Dilan Dal

**Veri.** BOLD (634 kayıt) ve NCBI (415 kayıt, 04.12.2026) COI kayıtları indirildi; ham dosyalar `data/raw/` altında değiştirilmeden duruyor. Temizleme (≥500 bp, N ≤ %1, iç stop kodonu yok [Tablo 2], belirsiz tür adı ayrı) sonrası BOLD 592, NCBI 401 kayıt kaldı; BOLD–NCBI tekrarları (426) çıkarılınca **567 kayıt, 33 tür** elde edildi (ön koşul: ≥8 tür, ≥80 dizi sağlandı). Filtre akış tablosu ve veri sözlüğü depoda.

**Hizalama ve uzaklık.** 510 bp'lik ortak, boşluksuz pencerede 416 *Capoeta* + 3 *Luciobarbus* (dış grup) dizisi hizalandı (419 dizi, 26 tür). p ve K2P matrisleri hesaplandı.

**İlk bulgular.** Barkod boşluğu 5 türde var (C. anamisensis, C. antalyensis, C. caelestis, C. sieboldii, C. trutta); n ≥ 2 olan 25 türün 20'sinde yok. NJ (K2P, 1000 bootstrap) ağacında 25 türün yalnızca 7'si monofiletik. 415 dizinin 257'sinin en yakın komşusu aynı türden, 145'inde başka türle aynı/eşit uzaklıkta (paylaşılan haplotip), 13'ünde başka tür daha yakın (olası yanlış tanımlama). En çarpıcı örnekler: *C. erhani*/*C. turani*, *C. pestai*/*C. mauricii*, *C. baliki*/*C. tinca* aynı haplotipleri paylaşıyor; `KU312395.1` (*C. turani*) kendi türünden %7,8 uzak.

**Karşılaşılan sorun ve çözümü.** İlk hizalamada 7 dizi bozulmuştu (tür içi K2P'yi 0,3–0,6'ya şişirip ağaçta uzun dallar oluşturuyordu). Ham dizilerden yeniden yerleştirilerek düzeltildi, eski hizalamada nedensiz eksik 79 kayıt eklendi (ayrıntı: `DUZELTMELER.md`).

**Sıradaki işler.** (1) ML (IQ-TREE) ağacının düzeltilmiş hizalamayla yeniden kurulması ve NJ ile karşılaştırılması; (2) 13 "yanlış" kaydın NCBI BLAST ile kontrolü; (3) ağaçların iTOL'da renklendirilmesi ve bulguların literatürle yorumu; (4) koordinatı olan 221 kayıtla örnekleme haritası hazır, havza renklendirmesi eklenebilir; (5) rapor ve sunum.
