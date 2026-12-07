"""Ortak yardımcı fonksiyonlar (yalnızca numpy + pandas)."""
import numpy as np, pandas as pd
from pathlib import Path
R = Path(__file__).resolve().parents[1]
P = lambda *a: R.joinpath(*a)

def read_fa(path):
    d, k = {}, None
    for l in open(path):
        l = l.strip()
        if l.startswith('>'): k = l[1:].split()[0]; d[k] = ''
        elif k: d[k] += l
    return d

def write_fa(path, d, wrap=70):
    with open(path, 'w') as o:
        for k, s in d.items():
            o.write(f'>{k}\n')
            for i in range(0, len(s), wrap): o.write(s[i:i+wrap] + '\n')

def tur_adi(isim):                       # 'KC500372.1__NCBI__Capoeta_capoeta' -> 'Capoeta capoeta'
    return ' '.join(isim.split('__')[2].split('_')[:2])
def tur_tam(isim): return isim.split('__')[2].replace('_', ' ')
def dis_grup_mu(isim): return '__OUTGROUP__' in isim

def yerlestir(seq, ref, k=15):
    """Dizi (hizasız ham) -> ref penceresine yerleştirilir. COI'de indel olmadığı için
    k-mer oylamasıyla tek bir kayma (d) yeterlidir. Döner: (pencere_dizisi, d, oy)"""
    seq = seq.upper().replace('-', '')
    idx = {}
    for i in range(len(ref) - k):
        idx.setdefault(ref[i:i+k], i)
    oy = {}
    for i in range(len(seq) - k):
        j = idx.get(seq[i:i+k])
        if j is not None: oy[j - i] = oy.get(j - i, 0) + 1
    if not oy: return None, None, 0
    d, v = max(oy.items(), key=lambda x: x[1])
    w = ''.join(seq[j - d] if 0 <= j - d < len(seq) else '-' for j in range(len(ref)))
    return w, d, v

def uzaklik_matrisleri(seqs):
    """ACGT dışı (N, IUPAC, -) eksik sayılır; ikili silme. Döner: p, K2P, ortak_site"""
    A = np.array([list(s.upper()) for s in seqs])
    H = [(A == b).astype(np.float64) for b in "ACGT"]
    V = sum(H); n = V @ V.T
    same = sum(h @ h.T for h in H)
    ts = H[0] @ H[2].T + H[2] @ H[0].T + H[1] @ H[3].T + H[3] @ H[1].T
    with np.errstate(divide='ignore', invalid='ignore'):
        p = (n - same) / n
        Pp = ts / n; Q = (n - same - ts) / n
        k2p = -0.5*np.log(1 - 2*Pp - Q) - 0.25*np.log(1 - 2*Q)
    k2p = np.where(np.isfinite(k2p), np.maximum(k2p, 0.0), np.nan)
    np.fill_diagonal(p, 0); np.fill_diagonal(k2p, 0)
    return p, k2p, n
