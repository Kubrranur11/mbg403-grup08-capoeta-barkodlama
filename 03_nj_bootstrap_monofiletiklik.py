"""K2P uzaklığıyla Neighbor-Joining ağacı + 1000 bootstrap + tür monofiletikliği tablosu.
Yalnızca numpy/pandas gerekir. Çalıştırma: python notebooks/03_nj_bootstrap_monofiletiklik.py [B]"""
import sys, os, numpy as np, pandas as pd
from multiprocessing import Pool
from ortak import *

def nj(D):
    """Klasik Saitou-Nei NJ. Döner: kenarlar [(çocuk, ebeveyn, uzunluk)], kök, node->maske (yaprak bitmask), bölünmeler"""
    n = len(D); D = D.astype(float).copy(); act = list(range(n))
    mask = {i: 1 << i for i in range(n)}; edges = []; splits = []; nxt = n
    while len(act) > 3:
        m = len(act); r = D.sum(1)
        Q = (m - 2) * D - r[:, None] - r[None, :]; np.fill_diagonal(Q, np.inf)
        i, j = divmod(int(np.argmin(Q)), m)
        if i > j: i, j = j, i
        dij = D[i, j]; bi = dij / 2 + (r[i] - r[j]) / (2 * (m - 2)); bj = dij - bi
        u = nxt; nxt += 1
        edges += [(act[i], u, max(bi, 0.0)), (act[j], u, max(bj, 0.0))]
        mask[u] = mask[act[i]] | mask[act[j]]; splits.append(mask[u])
        du = (D[i] + D[j] - dij) / 2
        D[i, :] = du; D[:, i] = du; D[i, i] = 0
        D = np.delete(np.delete(D, j, 0), j, 1); act[i] = u; del act[j]
    a, b, c = act; la = (D[0, 1] + D[0, 2] - D[1, 2]) / 2
    edges += [(a, nxt, max(la, 0.0)), (b, nxt, max(D[0, 1] - la, 0.0)), (c, nxt, max(D[0, 2] - la, 0.0))]
    return edges, nxt, mask, splits

def k2p_codes(H):
    V = sum(H); n = V @ V.T; same = sum(h @ h.T for h in H)
    ts = H[0] @ H[2].T + H[2] @ H[0].T + H[1] @ H[3].T + H[3] @ H[1].T
    with np.errstate(divide='ignore', invalid='ignore'):
        P_ = ts / n; Q = (n - same - ts) / n
        d = -0.5 * np.log(1 - 2 * P_ - Q) - 0.25 * np.log(1 - 2 * Q)
    d = np.where(np.isfinite(d), d, 5.0); np.fill_diagonal(d, 0); return d

def canon(m, ALL, n):
    if m & 1: m = ALL ^ m
    c = bin(m).count('1'); return m if 2 <= c <= n - 2 else None

_H = None
def _boot(seed):
    rng = np.random.default_rng(seed); W = _H[0].shape[1]; idx = rng.integers(0, W, W)
    d = k2p_codes([h[:, idx] for h in _H]); n = d.shape[0]; ALL = (1 << n) - 1
    _, _, _, sp = nj(d)
    return {c for c in (canon(m, ALL, n) for m in sp) if c}

def selftest():
    # bilinen ağaçtan türetilen toplamsal matriste NJ ağaçtaki uzaklıkları aynen geri vermeli
    rng = np.random.default_rng(1); n = 9; D = np.zeros((n, n))
    # rastgele ağaç: her yeni yaprak mevcut bir kenara asılır -> yol uzaklıklarını elle kur
    import itertools
    adj = {0: {1: 1.0, 2: 2.0}, 1: {0: 1.0}, 2: {0: 2.0}}; nxt = 100
    edges = [(1, 0, 1.0), (2, 0, 2.0)]
    # yıldız tabanlı basit toplamsal ağaç: 3 yaprak merkezde, diğerleri merkez zincirine
    leaves = list(range(n)); L = rng.uniform(.5, 2, n); pos = rng.uniform(0, 3, n)
    for a, b in itertools.combinations(leaves, 2): D[a, b] = D[b, a] = L[a] + L[b] + abs(pos[a] - pos[b])   # "kirpik" (caterpillar) ağaç
    e, root, mask, sp = nj(D)
    adj = {}
    for ch, pa, l in e: adj.setdefault(ch, {})[pa] = l; adj.setdefault(pa, {})[ch] = l
    def path(a, b):
        st = [(a, None, 0.0)]
        while st:
            x, p, d = st.pop()
            if x == b: return d
            for y, l in adj[x].items():
                if y != p: st.append((y, x, d + l))
    err = max(abs(path(a, b) - D[a, b]) for a, b in itertools.combinations(leaves, 2))
    assert err < 1e-9, err
    print('NJ öz-sınaması geçti (toplamsal matriste uzaklık hatası %.2e)' % err)

if __name__ == '__main__':
    selftest()
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    aln = read_fa(P('data/processed/hizali_duzeltilmis.fasta')); names = list(aln); n = len(names)
    seqs = [aln[k].upper() for k in names]; A = np.array([list(s) for s in seqs])
    _H = [(A == b).astype(float) for b in 'ACGT']
    D = k2p_codes(_H); ALL = (1 << n) - 1
    edges, root, mask, splits = nj(D)
    og = sum(1 << i for i, k in enumerate(names) if dis_grup_mu(k))
    print(f'{n} dizi, NJ kuruldu; bootstrap {B} tekrar, işlemci: {os.cpu_count()}')
    with Pool(os.cpu_count()) as pool:
        counts = {}
        for t, res in enumerate(pool.imap_unordered(_boot, range(B), chunksize=2)):
            for c in res: counts[c] = counts.get(c, 0) + 1
            if (t + 1) % 100 == 0: print('  bootstrap', t + 1, flush=True)
    sup = lambda m: (lambda c: round(100 * counts.get(c, 0) / B) if c else None)(canon(m, ALL, n))

    # ---- dış gruba göre köklendirme ve Newick
    adj = {}
    for ch, pa, l in edges: adj.setdefault(ch, []).append((pa, l)); adj.setdefault(pa, []).append((ch, l))
    kok_kenar = [(ch, pa, l) for ch, pa, l in edges if mask[ch] in (og, ALL ^ og)]
    assert kok_kenar, 'Dış grup tek bir kolda toplanmıyor (monofiletik değil)'
    ch0, pa0, l0 = kok_kenar[0]
    nodes = []                                   # (maske, destek) tüm iç düğümler (köklü ağaçta)
    def sub(x, p):
        if x < n: return names[x], 1 << x
        parts = []; m = 0
        for y, l in adj[x]:
            if y == p: continue
            s, mm = sub(y, x); parts.append(f'{s}:{max(l, 0.0) + 0.0:.6f}'); m |= mm
        nodes.append((m, sup(m)))
        return '(' + ','.join(parts) + f'){sup(m) if sup(m) is not None else ""}', m
    s1, m1 = sub(ch0, pa0); s2, m2 = sub(pa0, ch0)
    nwk = f'({s1}:{l0/2:.6f},{s2}:{l0/2:.6f});'
    open(P('results/nj_k2p_1000boot_koklu.nwk'), 'w').write(nwk)

    # ---- monofiletiklik tablosu (tür düzeyi; alt türler cins+tür adına katılır, dış grup hariç)
    tur = {k: tur_adi(k) for k in names if not dis_grup_mu(k)}
    rows = []
    for s in sorted(set(tur.values())):
        idx = [i for i, k in enumerate(names) if tur.get(k) == s]; sm = sum(1 << i for i in idx); k_ = len(idx)
        if k_ == 1: rows.append(dict(Tur=s, Ornek=1, Monofiletik='Değerlendirilemez (n=1)', Bootstrap_destek='')); continue
        mono = any(m == sm for m, _ in nodes)
        if mono:
            rows.append(dict(Tur=s, Ornek=k_, Monofiletik='Evet', Bootstrap_destek=sup(sm)))
        else:
            # çekirdek küme: türün dizilerinin >= %80'ini içeren en küçük küme (aykırı tek dizi MRCA'yı köke taşımasın)
            esik = max(2, int(0.8 * k_))
            cand = [(bin(m).count('1'), m) for m, d in nodes if bin(m & sm).count('1') >= esik]
            _, mm = min(cand)
            yab = [names[i].split('__')[0] + ' (' + tur[names[i]] + ')' for i in range(n) if (mm >> i) & 1 and tur.get(names[i]) != s]
            dis = [names[i].split('__')[0] for i in idx if not (mm >> i) & 1]
            rows.append(dict(Tur=s, Ornek=k_, Monofiletik='Hayır', Bootstrap_destek=sup(sm),
                             Kume_icindeki_yabanci=len(yab), Kume_icindeki_yabanci_diziler='; '.join(yab[:10]) + (' ...' if len(yab) > 10 else ''),
                             Kumenin_disinda_kalan_kendi_dizileri='; '.join(dis)))
    mt = pd.DataFrame(rows); mt['Kume_icindeki_yabanci'] = mt.Kume_icindeki_yabanci.astype('Int64'); mt.to_csv(P('results/monofiletiklik_tablosu_NJ.csv'), index=False)
    print(mt[['Tur', 'Ornek', 'Monofiletik', 'Bootstrap_destek']].to_string(index=False))
    print('Monofiletik tür sayısı:', int((mt.Monofiletik == 'Evet').sum()), '/', int((mt.Ornek > 1).sum()), '(n>=2 olan tür)')
