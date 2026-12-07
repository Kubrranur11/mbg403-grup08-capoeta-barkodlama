"""BOLD + NCBI ham verisinden birleşik temiz tabloya giden filtre akışını yeniden üretir.
Çalıştırma: python notebooks/01_filtre_akisi.py   (depo kökünden)  - yalnızca pandas gerekir."""
import re, pandas as pd
from pathlib import Path
R = Path(__file__).resolve().parents[1]
P = lambda *a: R.joinpath(*a)

# Omurgalı mitokondriyal genetik kod (Tablo 2)
KOD = dict(zip([a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'],
               "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"))
def ic_stop_yok(s):          # 3 okuma çerçevesinden en az biri stopsuz mu
    for k in range(3):
        p = s[k:]; p = p[:len(p)//3*3]
        aa = ''.join(KOD.get(p[i:i+3], 'X') for i in range(0, len(p), 3))
        if '*' not in aa.rstrip('*'):
            return True
    return False

adlar_belirsiz = lambda s: (not re.match(r'^[A-Z][a-z]+ [a-z]+', s)) or bool(re.search(r'\b(sp|cf|aff)\.|\s[xX]\s', s))

satir = []
def ekle(grup, adim, kalan, elenen, not_=''):
    satir.append(dict(Grup=grup, Adim=adim, Kalan=kalan, Elenen=elenen, Aciklama=not_))

# ---------------- BOLD ----------------
b = pd.read_csv(P('data/raw/bold_result.tsv'), sep='\t', dtype=str)
b['nuc'] = b.nuc.fillna('').str.upper().str.replace('-', '', regex=False)
n0 = len(b); ekle('BOLD', 'Ham BOLD kaydı (Capoeta, COI-5P)', n0, 0)
b = b[(b.marker_code == 'COI-5P') & (b.nuc.str.len() > 0)]; ekle('BOLD', 'COI-5P belirteci ve dizisi mevcut', len(b), n0-len(b)); n=len(b)
b = b[b.nuc.str.len() >= 500]; ekle('BOLD', 'Uzunluk >= 500 bp', len(b), n-len(b)); n=len(b)
b = b[b.nuc.str.count('N')/b.nuc.str.len() <= 0.01]; ekle('BOLD', 'N oranı <= %1', len(b), n-len(b)); n=len(b)
b['sp'] = b.species.fillna('')
b_belirsiz = b[b.sp.map(adlar_belirsiz)]
b = b[~b.sp.map(adlar_belirsiz)]; ekle('BOLD', 'Tür adı belirsiz (cins düzeyi, sp., cf., melez) ayrıldı', len(b), n-len(b)); n=len(b)
ok = b.nuc.map(ic_stop_yok); b = b[ok]; ekle('BOLD', 'İç stop kodonu yok (Tablo 2)', len(b), n-len(b)); n=len(b)

# ---------------- NCBI ----------------
ham = {}; k = None
for l in open(P('data/raw/ncbi_capoeta_ham_2026-12-04.fasta')):
    l = l.strip()
    if l.startswith('>'): k = l[1:]; ham[k] = ''
    elif k: ham[k] += l.upper()
nc = pd.read_csv(P('data/processed/birlesik_capoeta_temiz.csv'), dtype=str)
ncbi = nc[nc.kaynak == 'NCBI']
ekle('NCBI', 'Ham NCBI kaydı (Capoeta[Organism] AND (COI OR COX1))', len(ham), 0)
neden = {}
for h, s in ham.items():
    i = h.split()[0]
    if i in set(ncbi.kayit_id): continue
    ad = ' '.join(h.split()[1:3]); hh = h
    if 'complete genome' in hh: r = 'RefSeq tam mitogenom kaydı (NC_), COI ayrı çıkarılmamış'
    elif len(s) < 500: r = '< 500 bp'
    elif re.search(r'\s[xX]\s', hh): r = 'Melez kayıt (x)'
    elif ' sp.' in hh: r = 'Tür adı belirsiz (sp.)'
    else: r = 'Diğer'
    neden.setdefault(r, []).append(i)
n = len(ham)
for r, ids in neden.items():
    n -= len(ids); ekle('NCBI', r, n, len(ids), ', '.join(ids))
assert n == len(ncbi), (n, len(ncbi))

# ---------------- Birleştirme ----------------
n = len(b) + len(ncbi)
ekle('Birleşik', 'BOLD temiz + NCBI temiz (tekrarlar dahil)', n, 0, f'BOLD {len(b)} + NCBI {len(ncbi)}')
acc_n = set(ncbi.kayit_id.str.split('.').str[0]); bid = set(ncbi.bold_id.dropna())
acc = b.insdc_acs.fillna('').str.split('.').str[0]
dup1 = acc.isin(acc_n) | b.processid.isin(bid)
n -= dup1.sum(); ekle('Birleşik', 'BOLD kaydı NCBI ile aynı kayıt (GenBank no / BOLD id eşleşmesi)', n, int(dup1.sum()))
b = b[~dup1]
nseq = set(ncbi.dizi.str.upper()); dup2 = b.nuc.isin(nseq)
n -= dup2.sum(); ekle('Birleşik', 'BOLD kaydı NCBI ile birebir aynı dizi', n, int(dup2.sum()), 'Numarası farklı ama dizi aynı: aynı örnek iki kez sayılmasın diye')
b = b[~dup2]
assert set(b.processid) == set(nc[nc.kaynak == 'BOLD'].kayit_id), 'BOLD seti birleşik tabloyla uyuşmuyor'
assert n == len(nc)
t = pd.DataFrame(satir); t.to_csv(P('results/filtre_akis_01.csv'), index=False)
print(t[['Grup', 'Adim', 'Kalan', 'Elenen']].to_string(index=False))
print('BOLD temiz kayıt kümesi birleşik tabloyla BİREBİR eşleşti.')
