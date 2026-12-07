"""IQ-TREE .treefile (destek değerli) için tür monofiletikliği tablosu; NJ ile karşılaştırır.
Kullanım: python notebooks/06_ml_monofiletiklik.py ml_v2.treefile"""
import sys, re, pandas as pd
from ortak import *
sys.setrecursionlimit(20000)
def parse(t):
    t = t.strip().rstrip(';'); pos = 0
    def node():
        nonlocal pos
        if t[pos] == '(':
            pos += 1; ch = [node()]
            while t[pos] == ',': pos += 1; ch.append(node())
            pos += 1; m = re.match(r'([^:,()]*)(?::([-\d.eE]+))?', t[pos:]); pos += m.end()
            return dict(ch=ch, name='', sup=m.group(1))
        m = re.match(r'([^:,()]+)(?::([-\d.eE]+))?', t[pos:]); pos += m.end()
        return dict(ch=[], name=m.group(1), sup='')
    return node()
tree = parse(open(sys.argv[1]).read())
leaves = []
def walk(x):
    if not x['ch']: x['i'] = len(leaves); leaves.append(x['name']); x['m'] = 1 << x['i']
    else:
        x['m'] = 0
        for c in x['ch']: walk(c); x['m'] |= c['m']
walk(tree); n = len(leaves); ALL = (1 << n) - 1
cl = {}; stack = [tree]
while stack:
    x = stack.pop()
    if x['ch']: cl[x['m']] = x['sup']; cl[ALL ^ x['m']] = x['sup']; stack += x['ch']
tur = {k: tur_adi(k) for k in leaves if not dis_grup_mu(k)}; rows = []
for s in sorted(set(tur.values())):
    sm = sum(1 << i for i, k in enumerate(leaves) if tur.get(k) == s); k_ = bin(sm).count('1')
    if k_ == 1: continue
    mono = sm in cl
    rows.append(dict(Tur=s, Ornek_ML=k_, Monofiletik_ML='Evet' if mono else 'Hayır', Destek_ML=cl[sm] if mono else ''))
ml = pd.DataFrame(rows); print(ml.to_string(index=False)); print('Monofiletik:', (ml.Monofiletik_ML == 'Evet').sum(), '/', len(ml))
try:
    nj = pd.read_csv(P('results/monofiletiklik_tablosu_NJ.csv')).rename(columns={'Monofiletik': 'Monofiletik_NJ', 'Bootstrap_destek': 'Destek_NJ'})
    cmp_ = nj[['Tur', 'Ornek', 'Monofiletik_NJ', 'Destek_NJ']].merge(ml, on='Tur', how='outer')
    cmp_['Fark'] = cmp_.Monofiletik_NJ != cmp_.Monofiletik_ML
    cmp_.to_csv(P('results/NJ_ML_karsilastirma.csv'), index=False); print('Yazıldı: results/NJ_ML_karsilastirma.csv')
except Exception as e: print('NJ tablosu bulunamadı:', e)
