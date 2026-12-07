"""1) Hizalamadaki bozuk dizileri ham dizilerden yeniden yerleştirerek düzeltir,
2) p / K2P matrislerini, barkod boşluğu tablosunu, şüpheli kayıt listesini ve grafikleri üretir.
Çalıştırma: python notebooks/02_hizalama_duzelt_ve_uzaklik.py"""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ortak import *

old = read_fa(P('data/processed/hizali_kirpilmis_ESKI.fasta'))
c = pd.read_csv(P('data/processed/birlesik_capoeta_temiz.csv'), dtype=str).set_index('kayit_id')
ref = old['KC500372.1__NCBI__Capoeta_capoeta'].upper(); W = len(ref)

# ---- 1) Tüm 567 kaydı pencereye yerleştir; pencereyi tam kaplayanları belirle
yer = {}
for kid, r in c.iterrows():
    w, d, oy = yerlestir(r.dizi, ref)
    yer[kid] = dict(w=w, d=d, oy=oy, uz=len(r.dizi.replace('-', '')))
tam = {k for k, v in yer.items() if v['w'] and '-' not in v['w']}

# ---- 2) Eski hizalamayı ham dizilerle karşılaştır (hata tespiti)
bozuk = []
for name, s_old in old.items():
    kid = name.split('__')[0]
    if kid in c.index and yer[kid]['w'] != s_old.upper(): bozuk.append(kid)
eski_idler = {n.split('__')[0] for n in old}
print(f'Eski hizalama: {len(old)} dizi; ham diziden yeniden yerleştirilince FARKLI çıkan (bozuk): {len(bozuk)} -> {bozuk}')
assert all(k in tam for k in bozuk)
pd.DataFrame({'Kayit_ID': bozuk, 'Tur': [c.loc[k, 'tur'] for k in bozuk],
              'Sorun': 'Eski hizalamada dizinin bir bölümü ham diziyle uyuşmuyordu (okuma çerçevesi/uzun dal); ham diziden yeniden yerleştirildi'}
             ).to_csv(P('results/duzeltilen_diziler.csv'), index=False)

# ---- 3) Yeni hizalama: pencereyi tam kaplayan TÜM kayıtlar + dış grup (kural açık ve tekrarlanabilir)
yeni = {}
for kid, r in c.iterrows():
    if kid in tam: yeni[f"{kid}__{r.kaynak}__{r.tur.replace(' ', '_')}"] = yer[kid]['w']
for n, sq in old.items():
    if dis_grup_mu(n): yeni[n] = sq.upper()
write_fa(P('data/processed/hizali_duzeltilmis.fasta'), yeni)
dahil = {n.split('__')[0] for n in yeni}
eklenen = sorted(k for k in dahil if k in c.index and k not in eski_idler)
print(f'Yeni hizalama: {len(yeni)} dizi (ingroup {len(yeni)-3} + dış grup 3). Eskiye göre eklenen: {len(eklenen)}')
pd.DataFrame({'Kayit_ID': eklenen, 'Tur': [c.loc[k, 'tur'] for k in eklenen], 'Kaynak': [c.loc[k, 'kaynak'] for k in eklenen],
              'Not': 'Pencereyi tam kapladığı halde eski hizalamada yoktu (nedeni belgelenmemiş); eklendi'}
             ).to_csv(P('results/hizalamaya_eklenen_kayitlar.csv'), index=False)
gir = []
for kid in c.index:
    if kid in dahil: continue
    v = yer[kid]
    gir.append(dict(Kayit_ID=kid, Kaynak=c.loc[kid, 'kaynak'], Tur=c.loc[kid, 'tur'], Ulke=c.loc[kid, 'ulke'], Uzunluk=v['uz'],
                    Pencere_basindan_eksik_bp=max(v['d'], 0), Neden='Ortak 510 bp pencereyi tam kaplamıyor (5\' ucu kısa)'))
gir = pd.DataFrame(gir); gir.to_csv(P('results/hizalamaya_girmeyen_kayitlar.csv'), index=False)
print('Hizalamaya girmeyen:', len(gir))
ft = pd.read_csv(P('results/filtre_akis_01.csv'))
ft = pd.concat([ft, pd.DataFrame([
    dict(Grup='Hizalama', Adim='Ortak 510 bp pencereyi tam kaplamayan kayıtlar çıkarıldı', Kalan=len(dahil) - 3, Elenen=len(gir), Aciklama='Boşluksuz (gap-free) ortak pencere için'),
    dict(Grup='Hizalama', Adim='Dış grup eklendi (Luciobarbus: L. mursa, L. barbulus, L. graellsii)', Kalan=len(yeni), Elenen=0, Aciklama='Ham dış grup dosyasında 413 kayıt vardı; 3 tür temsilcisi')])])
ft.to_csv(P('results/filtre_akis_tablosu.csv'), index=False)

# ---- 4) Alternatif ortak pencereler (isteğe bağlı genişletme için)
st = np.array([yer[k]['d'] if yer[k]['d'] is not None else 10**6 for k in c.index])
en = np.array([yer[k]['d'] + yer[k]['uz'] if yer[k]['d'] is not None else -1 for k in c.index])
tur2 = c.tur.str.split().str[:2].str.join(' ').values
alt = []
for L in (350, 400, 450, 480, 510):
    best = max(((st <= S) & (en >= S + L)).sum() for S in range(0, W - L + 1))
    S = [S for S in range(0, W - L + 1) if ((st <= S) & (en >= S + L)).sum() == best][0]
    m = (st <= S) & (en >= S + L)
    alt.append(dict(Ortak_uzunluk_bp=L, Pencere_baslangic=S, Kayit_sayisi=int(m.sum()), Tur_sayisi=len(set(tur2[m]))))
pd.DataFrame(alt).to_csv(P('results/pencere_alternatifleri.csv'), index=False); print(pd.DataFrame(alt).to_string(index=False))

# ---- 5) Uzaklık matrisleri
names = list(yeni); seqs = [yeni[n] for n in names]
p, k2p, nn = uzaklik_matrisleri(seqs)
assert not np.isnan(k2p).any()
pd.DataFrame(p, index=names, columns=names).round(6).to_csv(P('results/p_uzaklik_matrisi.csv'))
pd.DataFrame(k2p, index=names, columns=names).round(6).to_csv(P('results/k2p_uzaklik_matrisi.csv'))
# eski K2P ile iyi dizilerde karşılaştırma (doğrulama)
eski = pd.read_csv(P('data/processed/k2p_ESKI.csv'), index_col=0) if P('data/processed/k2p_ESKI.csv').exists() else None
if eski is not None:
    iyi = [n for n in names if n.split('__')[0] not in bozuk and n in eski.index]
    ix = [names.index(n) for n in iyi]
    print('Eski K2P ile fark (bozuk olmayan çiftler), maks:', float(np.abs(eski.loc[iyi, iyi].values - k2p[np.ix_(ix, ix)]).max()))

# ---- 6) Barkod boşluğu (tür düzeyi; alt türler cins+tür adına katılır; dış grup hariç)
ing = [i for i, n in enumerate(names) if not dis_grup_mu(n)]
sp = np.array([tur_adi(names[i]) for i in ing]); idn = [names[i].split('__')[0] for i in ing]
D = k2p[np.ix_(ing, ing)]
same = sp[:, None] == sp[None, :]
eye = np.eye(len(ing), dtype=bool)
rows = []
Dcon = np.where(same & ~eye, D, np.inf); Dhet = np.where(~same, D, np.inf)
d_con = Dcon.min(1); d_het = Dhet.min(1)
durum = np.where(~np.isfinite(d_con), 'Tek örnek', np.where(d_con < d_het - 1e-12, 'Doğru', np.where(abs(d_con - d_het) <= 1e-12, 'Belirsiz', 'Yanlış')))
for s in sorted(set(sp)):
    m = sp == s; n = int(m.sum())
    mx = max(D[np.ix_(m, m)].max(), 0.0) if n > 1 else np.nan
    mn = max(Dhet[m].min(), 0.0)
    en_yakin = sp[np.argmin(np.where(m[:, None], Dhet, np.inf).min(0) if False else Dhet[m].min(0))]
    rows.append(dict(Tur=s, Ornek_Sayisi=n, Max_Tur_Ici_K2P=round(mx, 5) if n > 1 else '', Min_Turler_Arasi_K2P=round(mn, 5),
                     En_Yakin_Tur=en_yakin, Barkod_Boslugu_Var_Mi=('Değerlendirilemez (n=1)' if n == 1 else bool(mn > mx)),
                     Dogru_NN=int((durum[m] == 'Doğru').sum()), Belirsiz_NN=int((durum[m] == 'Belirsiz').sum()), Yanlis_NN=int((durum[m] == 'Yanlış').sum())))
bt = pd.DataFrame(rows); bt.to_csv(P('results/barkod_boslugu_tablosu.csv'), index=False)
print(bt.to_string(index=False))
t2 = pd.DataFrame({s: [D[np.ix_(sp == a, sp == s)].min() for a in sorted(set(sp))] for s in sorted(set(sp))}, index=sorted(set(sp)))
t2.round(5).to_csv(P('results/tur_arasi_min_k2p.csv'))

# ---- 7) Şüpheli kayıtlar: en yakın komşusu başka tür olanlar
sus = []
for a in range(len(ing)):
    if durum[a] in ('Yanlış', 'Belirsiz'):
        j = int(np.argmin(Dhet[a])); esit = sorted({sp[x] for x in np.where(np.abs(Dhet[a] - d_het[a]) < 1e-12)[0]})
        sus.append(dict(Kayit_ID=idn[a], Kaynak=names[ing[a]].split('__')[1], Etiketli_Tur=sp[a],
                        Tur_Ici_En_Yakin_K2P=round(d_con[a], 5), En_Yakin_Baska_Tur=sp[j], En_Yakin_Baska_Tur_Kaydi=idn[j],
                        Baska_Tur_Min_K2P=round(d_het[a], 5), Esit_Uzaklikta_Turler='; '.join(esit),
                        Durum=('Yanlış: başka tür daha yakın' if durum[a] == 'Yanlış' else 'Belirsiz: başka türle aynı/eşit uzaklıkta')))
sus = pd.DataFrame(sus).sort_values(['Durum', 'Etiketli_Tur', 'Kayit_ID'], ascending=[False, True, True])
sus.to_csv(P('results/supheli_kayitlar_hata_avi.csv'), index=False)
print('Şüpheli kayıt sayısı:', len(sus), sus.Durum.value_counts().to_dict(), '| toplam ingroup', len(ing))
print(sus.groupby(['Durum', 'Etiketli_Tur']).size().to_string())

# ---- 8) Grafikler
fig, ax = plt.subplots(1, 2, figsize=(14, 5.6))
v = bt[bt.Ornek_Sayisi > 1].copy(); v['x'] = v.Max_Tur_Ici_K2P.astype(float)
for val, col, lab in ((True, '#1f77b4', 'Barkod boşluğu var'), (False, '#d62728', 'Barkod boşluğu yok')):
    q = v[v.Barkod_Boslugu_Var_Mi == val]; ax[0].scatter(q.x, q.Min_Turler_Arasi_K2P, s=55, c=col, label=lab, edgecolor='w')
lim = max(v.x.max(), v.Min_Turler_Arasi_K2P.max()) * 1.1; ax[0].plot([0, lim], [0, lim], 'k--', label='1:1 çizgisi')
for _, r in v.iterrows():
    if r.Barkod_Boslugu_Var_Mi or r.x > 0.008: ax[0].annotate(r.Tur.replace('Capoeta ', 'C. '), (r.x, r.Min_Turler_Arasi_K2P), fontsize=7, xytext=(3, 3), textcoords='offset points')
ax[0].set(xlabel='Tür içi en büyük K2P', ylabel='Türler arası en küçük K2P', title='Barkod boşluğu: noktalar çizginin ÜSTÜNDEyse boşluk var'); ax[0].legend()
iu = np.triu_indices(len(ing), 1); dd = D[iu]; ss = same[iu]
bins = np.arange(0, 0.0925, 0.0025)
ax[1].hist(dd[ss], bins=bins, alpha=.65, color='#2ca02c', label=f'Tür içi (n={ss.sum()})'); ax[1].hist(dd[~ss], bins=bins, alpha=.65, color='#ff7f0e', label=f'Türler arası (n={(~ss).sum()})')
ax[1].set_yscale('log'); ax[1].set(xlabel='K2P uzaklığı', ylabel='Çift sayısı (log)', title='K2P uzaklık dağılımı (dış grup hariç)'); ax[1].legend()
plt.tight_layout(); plt.savefig(P('results/barkod_boslugu_grafik.png'), dpi=200); plt.close()
print('Dağılım dışında kalan çift sayısı (>0.0925):', int((dd > 0.0925).sum()), '| en büyük ingroup K2P:', round(float(dd.max()), 4))

# tür dağılımı + uzunluk (ham birleşik veri, 567 kayıt)
cc = c.copy(); cc['t2'] = cc.tur.str.split().str[:2].str.join(' '); cc['hizada'] = cc.index.isin(dahil)
g = cc.groupby('t2').hizada.agg(['sum', 'size']); g['girmeyen'] = g['size'] - g['sum']; g = g.sort_values('size')
fig, ax = plt.subplots(1, 2, figsize=(13, 7))
ax[0].barh(g.index, g['sum'], label='Hizalamada', color='#1f77b4'); ax[0].barh(g.index, g.girmeyen, left=g['sum'], label='Hizalamaya girmedi', color='#bbbbbb')
ax[0].set(xlabel='Dizi sayısı', title=f'Tür başına dizi (toplam {len(cc)})'); ax[0].legend(); ax[0].tick_params(axis='y', labelsize=7)
ax[1].hist(cc.uzunluk.astype(int).clip(upper=1000), bins=40, color='#555'); ax[1].set(xlabel='Dizi uzunluğu (bp; 1000+ birleştirildi)', ylabel='Dizi sayısı', title='Uzunluk dağılımı')
plt.tight_layout(); plt.savefig(P('results/tur_dagilimi_ve_uzunluk.png'), dpi=200); plt.close()
print('Tür sayısı (567 kayıtta):', cc.t2.nunique(), '| hizalamadaki tür:', cc[cc.hizada].t2.nunique())
