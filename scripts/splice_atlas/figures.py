"""Offline SVG of measured chromosome-pair counts, with a shared colour scale (not a karyotype)."""
from math import log1p
from genome import CHROM


def draw(pairs):
    lookup={(r['chr1'],r['chr2']):r for r in pairs}
    assert len(lookup)==len(pairs)==300
    maximum=max(r['models'] for r in pairs)
    svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1220 685" role="img" aria-labelledby="title desc">',
         '<title id="title">April tumour DNA: how many local joins link each pair of chromosomes?</title>',
         '<desc id="desc">Left: all 741 supported models. Right: the same count excluding 220 that touch a bounded tumour depth peak. Rows and columns are chromosomes; each model is counted once, not an independent somatic event. Numbers are printed in every occupied cell. See the companion TSV for all cells.</desc>',
         '<style>text{font-family:system-ui,sans-serif;fill:#193147}.head{font-size:20px;font-weight:bold}.lab{font-size:13px}.num{font-size:11px;font-variant-numeric:tabular-nums}.note{font-size:15px}</style>',
         '<rect width="1220" height="685" fill="white"/>']
    for panel in range(2):
        x0=52+610*panel;y0=86;s=22
        label=('All supported local DNA joins (741)','Not touching a flagged tumour depth peak (521)')[panel]
        svg.append(f'<text x="{x0-24}" y="34" class="head">{label}</text>')
        for i,a in enumerate(CHROM):
            svg.append(f'<text x="{x0-7}" y="{y0+i*s+15}" class="lab" text-anchor="end">{a[3:]}</text>')
            svg.append(f'<text x="{x0+i*s+11}" y="{y0-7}" class="lab" text-anchor="middle">{a[3:]}</text>')
            for j in range(i,len(CHROM)):
                b=CHROM[j];r=lookup[a,b];n=r['models']-(r['touch_peak'] if panel else 0);assert 0<=n<=maximum
                x=x0+j*s;y=y0+i*s;v=log1p(n)/log1p(maximum);rgb=tuple(round(c+(d-c)*v) for c,d in zip((247,250,250),(9,74,99)));fill='#%02x%02x%02x'%rgb
                svg.append(f'<g><title>{a} / {b}: {n} local models</title><rect x="{x}" y="{y}" width="21" height="21" fill="{fill}" stroke="#dae2e5" stroke-width="0.5"/>')
                if n:svg.append(f'<text x="{x+10.5}" y="{y+14.5}" text-anchor="middle" class="num" style="fill:{"white" if v>0.57 else "#172f37"}">{n}</text>')
                svg.append('</g>')
    svg.extend(['<text x="28" y="646" class="note">Diagonal: same chromosome. Above diagonal: between chromosomes. Blank cells in the grid are zero. Both panels use the same log colour scale.</text>',
                '<text x="28" y="670" class="note">GRCh38 primary chromosomes; orientation is not shown. Removing peak-touching models is a sensitivity view, not a change in DNA evidence tiers.</text></svg>'])
    return '\n'.join(svg)+'\n'
