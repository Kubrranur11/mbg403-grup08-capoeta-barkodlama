"""Örnekleme haritası: (1) taban haritalı, tıklanabilir HTML (Leaflet; açarken internet gerekir),
(2) taban haritasız PNG. Yalnızca pandas + matplotlib gerekir (folium gerekmez)."""
import json, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.cm as cm, matplotlib.colors as mc
from ortak import *
c = pd.read_csv(P('data/processed/birlesik_capoeta_temiz.csv'), dtype=str)
c['t2'] = c.tur.str.split().str[:2].str.join(' ')
c['ulke'] = c.ulke.replace({'Turkiye': 'Turkey'})                      # yazım birliği
x = c.dropna(subset=['enlem', 'boylam']).copy(); x['enlem'] = x.enlem.astype(float); x['boylam'] = x.boylam.astype(float)
# koordinat sağlama: Türkiye etiketli ama Türkiye dışında görünen noktalar
bb = lambda r: not (35.8 <= r.enlem <= 42.2 and 25.6 <= r.boylam <= 44.9)
sus = x[(x.ulke == 'Turkey') & x.apply(bb, axis=1)]
sus[['kayit_id', 'tur', 'ulke', 'enlem', 'boylam']].to_csv(P('results/koordinat_supheli.csv'), index=False)
print(f'Koordinatlı kayıt: {len(x)} / {len(c)} ({x.t2.nunique()} tür); ülke etiketi Türkiye ama konumu Türkiye dışı: {len(sus)}')
turler = sorted(x.t2.unique()); pal = [mc.to_hex(cm.tab20(i % 20) if i < 20 else cm.tab20b((i - 20) % 20)) for i in range(len(turler))]
renk = dict(zip(turler, pal))
x[['kayit_id', 'kaynak', 'tur', 'ulke', 'enlem', 'boylam']].to_csv(P('results/ornekleme_noktalari.csv'), index=False)

pts = [dict(id=r.kayit_id, src=r.kaynak, sp=r.tur, c=r.ulke if isinstance(r.ulke, str) else '?', lat=r.enlem, lon=r.boylam, col=renk[r.t2]) for r in x.itertuples()]
leg = ''.join(f'<div><span style="background:{renk[t]}"></span>{t} ({(x.t2 == t).sum()})</div>' for t in turler)
html = f'''<!doctype html><html><head><meta charset="utf-8"><title>Capoeta örnekleme haritası</title>
<link rel="stylesheet" href="https://unpkg.com/leaflet@1.9.4/dist/leaflet.css"/><script src="https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"></script>
<style>html,body,#m{{height:100%;margin:0}}#l{{position:absolute;z-index:999;right:10px;top:10px;background:#fffd;padding:8px;font:12px sans-serif;max-height:90%;overflow:auto;border-radius:6px}}
#l span{{display:inline-block;width:11px;height:11px;border-radius:50%;margin-right:6px}}</style></head><body><div id="m"></div><div id="l"><b>Tür (nokta sayısı)</b>{leg}</div>
<script>var P={json.dumps(pts, ensure_ascii=False)};var m=L.map('m');L.tileLayer('https://tile.openstreetmap.org/{{z}}/{{x}}/{{y}}.png',{{attribution:'&copy; OpenStreetMap'}}).addTo(m);
var b=[];P.forEach(function(p){{L.circleMarker([p.lat,p.lon],{{radius:6,color:'#222',weight:1,fillColor:p.col,fillOpacity:.85}}).bindPopup('<b>'+p.sp+'</b><br>'+p.id+' ('+p.src+')<br>'+p.c).addTo(m);b.push([p.lat,p.lon])}});m.fitBounds(b,{{padding:[30,30]}});</script></body></html>'''
open(P('results/ornekleme_haritasi.html'), 'w', encoding='utf-8').write(html)

fig, ax = plt.subplots(figsize=(11, 6.5))
for t in turler:
    q = x[x.t2 == t]; ax.scatter(q.boylam, q.enlem, s=40, c=renk[t], edgecolor='k', linewidth=.4, label=f'{t} ({len(q)})', alpha=.9)
ax.set(xlabel='Boylam (°D)', ylabel='Enlem (°K)', title=f'Örnekleme noktaları (n={len(x)}; taban harita yok, etkileşimli HTML için ornekleme_haritasi.html)')
ax.grid(alpha=.3); ax.legend(fontsize=6.5, ncol=2, loc='center left', bbox_to_anchor=(1, .5)); plt.tight_layout(); plt.savefig(P('results/ornekleme_haritasi.png'), dpi=200)
