"""kiyas.csv -> Pareto grafiği (tek HTML dosyası, kütüphanesiz SVG) + metin özeti.

Kullanım: python3 -I kod/pareto.py sonuclar/kiyas.csv sonuclar/pareto.html [--hepsi]
x ekseni: sıkıştırma süresi (log), y ekseni: bit/baz. Her araç ailesinin Pareto eğrisi çizilir.
Süreler makineden makineye kıyaslanamaz: her veri setinde yalnız o setin en son ölçüldüğü makinenin satırları ve her
(araç, ayar) için en son satır kullanılır. --hepsi bütün satırları çizer.
"""
import csv, sys, math, html
from collections import defaultdict

src, dst = sys.argv[1], sys.argv[2]
hepsi = '--hepsi' in sys.argv[3:]
rows = [r for r in csv.DictReader(open(src)) if r['geri_acma'] != 'HATA']
by = defaultdict(list)
for r in rows:
    by[r['veri']].append(r)
if not hepsi:
    for veri, rs in list(by.items()):
        mak = rs[-1]['makine']
        son = {}
        for r in rs:
            if r['makine'] == mak:
                son[(r['arac'], r['ayar'])] = r
        by[veri] = list(son.values())

RENK = {'dnacm': '#f0c4c9', 'dnacm2': '#e07a86', 'dnacm3': '#e07a86', 'visionc': '#c8102e', 'jarvis3': '#1f56c9',
        'geco3': '#7c3aed', 'naf': '#0d9488', 'zstd': '#d97706', 'xz': '#6b7280', 'bzip2': '#a3a3a3'}
W, H, ML, MR, MT, MB = 760, 420, 64, 150, 20, 48


def cephe(pts):
    """(süre, bpb) noktalarından Pareto cephesi: süre arttıkça bpb kesin düşenler."""
    out, best = [], float('inf')
    for t, b, r in sorted(pts, key=lambda p: (p[0], p[1])):
        if b < best:
            out.append((t, b, r)); best = b
    return out


bolumler, ozet = [], []
for veri, rs in sorted(by.items()):
    pts = [(max(float(r['sikistirma_sn']), 0.05), float(r['bit_baz']), r) for r in rs]
    t0, t1 = min(p[0] for p in pts), max(p[0] for p in pts)
    b0, b1 = min(p[1] for p in pts), max(p[1] for p in pts)
    lx0, lx1 = math.log10(t0) - 0.15, math.log10(t1) + 0.15
    pad = (b1 - b0) * 0.08 or 0.05
    y0, y1 = b0 - pad, b1 + pad
    X = lambda t: ML + (math.log10(t) - lx0) / (lx1 - lx0) * (W - ML - MR)
    Y = lambda b: MT + (y1 - b) / (y1 - y0) * (H - MT - MB)
    s = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{html.escape(veri)}">']
    for k in range(math.ceil(lx0), math.floor(lx1) + 1):
        x = X(10 ** k)
        s.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{MT}" y2="{H - MB}" class="g"/>'
                 f'<text x="{x:.1f}" y="{H - MB + 18}" text-anchor="middle">{10 ** k:g} sn</text>')
    for i in range(6):
        b = y0 + (y1 - y0) * i / 5
        s.append(f'<line x1="{ML}" x2="{W - MR}" y1="{Y(b):.1f}" y2="{Y(b):.1f}" class="g"/>'
                 f'<text x="{ML - 8}" y="{Y(b) + 4:.1f}" text-anchor="end">{b:.3f}</text>')
    aileler = defaultdict(list)
    for p in pts:
        aileler[p[2]['arac']].append(p)
    for a, ps in aileler.items():
        c = RENK.get(a, '#111')
        f = cephe(ps)
        if len(f) > 1:
            s.append('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>' %
                     (c, ' '.join(f'{X(t):.1f},{Y(b):.1f}' for t, b, _ in f)))
        for t, b, r in ps:
            s.append(f'<circle cx="{X(t):.1f}" cy="{Y(b):.1f}" r="4.5" fill="{c}"><title>{html.escape(a)} {html.escape(r["ayar"])}: '
                     f'{b:.4f} bit/baz, {t:.1f} sn, {r["sikistirma_mb"]} MB</title></circle>'
                     f'<text x="{X(t) + 7:.1f}" y="{Y(b) - 6:.1f}" class="l">{html.escape(r["ayar"])}</text>')
        en = min(ps, key=lambda p: p[1])
        ozet.append(f"{veri:10s} {a:8s} en iyi {en[1]:.4f} bit/baz ({en[2]['ayar']}, {en[0]:.1f} sn)")
    ly = MT + 10
    for a in aileler:
        s.append(f'<circle cx="{W - MR + 20}" cy="{ly}" r="5" fill="{RENK.get(a, "#111")}"/>'
                 f'<text x="{W - MR + 32}" y="{ly + 4}">{html.escape(a)}</text>')
        ly += 22
    s.append(f'<text x="{(ML + W - MR) / 2}" y="{H - 8}" text-anchor="middle">sıkıştırma süresi (log)</text></svg>')
    n = rs[0]['n_baz']
    bolumler.append(f'<section><h2>{html.escape(veri)} <small>{int(n):,} baz · düşük ve sol = iyi</small></h2>{"".join(s)}</section>')

doc = f"""<!DOCTYPE html><html lang="tr"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>VisionC Pareto</title><style>
:root{{color-scheme:light dark;--bg:light-dark(#fff,#0f1115);--ink:light-dark(#111,#e8e8e8);--mute:light-dark(#666,#999);--g:light-dark(#e6e6e6,#262a31)}}
body{{margin:0;padding:16px max(4vw,16px);background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,sans-serif}}
h1{{font-size:28px;margin:0 0 4px}}h2{{font-size:18px;margin:28px 0 6px}}small{{color:var(--mute);font-weight:400}}
svg{{width:100%;max-width:900px;height:auto}}svg text{{fill:var(--ink);font-size:12px}}svg .l{{fill:var(--mute);font-size:11px}}
.g{{stroke:var(--g)}}pre{{overflow-x:auto;font-size:13px}}</style></head><body>
<h1>VisionC — hız / boyut</h1><p style="color:var(--mute)">Kaynak: {html.escape(src.split('/')[-1])}</p>
{''.join(bolumler)}<h2>Özet</h2><pre>{html.escape(chr(10).join(ozet))}</pre></body></html>"""
open(dst, 'w').write(doc)
print('\n'.join(ozet))
