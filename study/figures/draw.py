import argparse
import csv
import gzip
import hashlib
import json
from datetime import datetime
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.path import Path as Curve
from matplotlib.patches import PathPatch, Polygon
import numpy as np
import pymupdf

base = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description="Redraw the five figures from the verified data.")
parser.add_argument("--inputs", type=Path, default=base / "data")
parser.add_argument("--output", type=Path, default=base.parent / "results/figures")
args = parser.parse_args()
inputs = args.inputs
args.output.mkdir(parents=True, exist_ok=True)
meta = json.loads((inputs / 'inputs.json').read_bytes())
assert meta['version'] == '0.1.0rc1'
blue, red, ink, gray = '#15579c', '#be3034', '#161616', '#656565'
long_dash, short_dash, dotted = (0,(5,2.25)), (0,(2.3,1.55)), (0,(1,1.6))
mpl.rcParams.update({
    'pdf.fonttype':42, 'font.family':'Arial', 'font.size':10.3, 'text.color':'black',
    'axes.spines.top':False, 'axes.spines.right':False, 'axes.linewidth':.7,
    'axes.labelsize':10.7, 'xtick.major.size':3, 'ytick.major.size':3,
    'xtick.major.width':.7, 'ytick.major.width':.7, 'axes.axisbelow':True,
    'mathtext.fontset':'custom', 'mathtext.rm':'Arial', 'mathtext.it':'Arial:italic',
    'mathtext.bf':'Arial:bold', 'lines.solid_capstyle':'round', 'lines.solid_joinstyle':'round'
})
assets = {}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    path = inputs / (name+'.csv.gz')
    assert sha(path) == meta['output_sha256'][path.name]
    with gzip.open(path, 'rt', encoding='utf8', newline='') as stream:
        return list(csv.DictReader(stream))


def save(fig, name, latex):
    path = args.output / (name+'.pdf')
    fig.savefig(path, metadata={'Creator':None, 'Producer':None, 'CreationDate':None})
    plt.close(fig)
    with pymupdf.open(path) as document:
        page = document[0]
        size = [v * 25.4/72 for v in (page.rect.width, page.rect.height)]
        fonts = [document.extract_font(x[0]) for x in page.get_fonts()]
        drawings = page.get_drawings()
        assert len(document) == 1 and not page.get_images() and drawings
        assert fonts and all(f[-1] for f in fonts) and size[0] <= 169
        assert all(page.rect.contains(pymupdf.Rect(w[:4])) for w in page.get_text('words'))
        sizes = [span['size'] for b in page.get_text('dict')['blocks'] for line in b['lines']
                 for span in line['spans'] if span['text'].strip()]
        assert min(sizes) >= 10 and max(sizes) <= 12
        if latex == 'graphical':
            assert all(abs(v - 50)<.001 for v in size) and min(sizes)>=10
        assets[name] = dict(file=path.name, sha256=sha(path), size_mm=size, raster_images=0,
                            vector_drawings=len(drawings), embedded_fonts=[f[0] for f in fonts],
                            smallest_glyph_pt=min(sizes), source_pdf=latex+'.pdf')
    print(name, path.name, 'OK')


def panel(ax, key, title):
    ax.text(0, 1.045, key, transform=ax.transAxes, fontsize=12, weight='bold', va='baseline')
    ax.annotate(title, (0,1.045), xycoords='axes fraction', xytext=(13,0),
                textcoords='offset points', fontsize=10.6, va='baseline')


def legend(fig, ax, n):
    fig.legend(*ax.get_legend_handles_labels(), ncol=n, loc='upper center', frameon=False,
               bbox_to_anchor=(.52,1), borderaxespad=.1, handletextpad=.45, handlelength=2,
               columnspacing=1.25, fontsize=10.2)


def percent_axis(ax, limits, ticks):
    ax.set_xscale('log')
    ax.set_xlim(*limits)
    ax.set_xticks(ticks, [str(n) for n in ticks])
    ax.set_ylim(-3,104)
    ax.set_yticks([0,25,50,75,100])
    ax.minorticks_off()
    ax.grid(axis='y', color='#dbdbdb', linewidth=.5)


def cdf(ax, values, label, color, style, width):
    lo, hi = ax.get_xlim()
    sorted_x = np.sort(values)
    assert lo < sorted_x[0] <= sorted_x[-1] < hi
    y = np.arange(len(values)+1) * 100 / len(values)
    ax.step(np.r_[lo,sorted_x,hi], np.r_[y,100], where='post', label=label,
            linewidth=width, color=color, linestyle=style)


def precision():
    rows = read('scan')
    fig, axes = plt.subplots(1,3,figsize=(6.5,2.87),sharey=True)
    fig.subplots_adjust(left=.094, right=.971, top=.788, bottom=.222, wspace=.22)
    for ax, key, name in zip(axes,'abc',('QM9','Lee','NCI')):
        data = [r for r in rows if r['source']==name]
        n, = {int(r['n']) for r in data}
        panel(ax, key, f'{name}  ($n$ = {n:,})')
        percent_axis(ax,(19,530),[20,50,100,200,500])
        ax.axvline(100, lw=.75, color='#898989', ls=dotted, zorder=0)
        for d, color, style, width in [(3,gray,long_dash,1.15), (4,blue,'-',1.6),
                                        (5,red,'-',1.7), (6,ink,short_dash,1.15)]:
            subset = [r for r in data if int(r['d'])==d]
            xx = [int(r['ppm']) for r in subset]
            assert xx == list(range(20,501))
            yy = [100*float(r['mixed_cert_fraction']) for r in subset]
            ax.step(xx,yy,where='post',color=color,ls=style,lw=width,label=f'{d} places')
            if d==4:
                y = yy[xx.index(100)]
                ax.plot(100,y,'o',color=blue,mec='white',mew=.85,ms=6,zorder=5)
                ax.annotate(f'{y:.1f}%', (100,y), xytext=(-9,6 if y<50 else -14),
                            textcoords='offset points', color=blue, ha='right',fontsize=10.2)
    axes[0].set_ylabel('Files certified [%]')
    fig.text(.53,.034,'Relative tolerance [ppm]',ha='center',fontsize=10.7)
    legend(fig,axes[0],4)
    save(fig,'Figure-1','precision')


def distributions():
    rows = read('direct')
    fig, axes = plt.subplots(1,2,figsize=(6.5,2.73))
    fig.subplots_adjust(left=.095, right=.966, top=.788, bottom=.232, wspace=.315)
    a, b = axes
    panel(a,'a','Width of the bracket')
    panel(b,'b','Error against the reference')
    percent_axis(a,(.00075,35),[.001,.01,.1,1,10])
    percent_axis(b,(.075,100),[.1,1,10,100])
    a.axvline(.1, color='#797979',lw=.85,ls=long_dash,zorder=0)
    for name, title, color, style in [('QM9','QM9 (4 places)',blue,'-'), ('G4','Lee (4 places)',red,long_dash),
                                      ('G16','Lee (6 places)',ink,short_dash), ('NCI4','NCI (4 places)',gray,dotted)]:
        selected = [r for r in rows if r['source']==name]
        error, upper, trial = [[float(r[f]) for r in selected] for f in ('actual_ppm','prop_ppm','trial_ppm')]
        cdf(a,(np.divide(upper,trial)-1)*100,title,color,style,1.38)
        cdf(b,np.divide(error,upper)*100,title,color,style,1.38)
    a.set_ylabel('Cumulative share [%]')
    a.set_xlabel(r'$100\,(U/T-1)$  [%]')
    center = b.get_position().x0 + b.get_position().width/2
    fig.text(center-.014,.085,r'$100\,R$',ha='right',fontsize=10.7)
    fig.text(center,.069,'ref',ha='center',fontsize=10.05)
    fig.text(center+.014,.085,r'$/U$  [%]',ha='left',fontsize=10.7)
    legend(fig,a,4)
    save(fig,'Figure-2','distributions')


def pairs():
    rows = read('pairs')
    fig, axes = plt.subplots(1,2,figsize=(6.5,3.15),sharex=True)
    fig.subplots_adjust(left=.183,right=.969,top=.858,bottom=.19,wspace=.725)
    for ax, key, outcome, color in zip(axes,'ab',('gained','lost'),(blue,red)):
        data = sorted([r for r in rows if r['outcome']==outcome],key=lambda r:float(r['sdf_lo_ppm']))
        panel(ax,key,f'{len(data)} matches {outcome}')
        ax.set_xlim(54,138)
        ax.set_xticks([60,80,100,120])
        ax.set_ylim(-.6,7.55)
        ax.axvline(100,ymax=.76 if outcome=='lost' else 1,color=gray,lw=.9,ls=(0,(4,2)))
        ax.set_yticks(range(len(data)),[r['i']+' / '+r['j'] for r in data])
        ax.tick_params(axis='y',length=0)
        ax.spines['left'].set_visible(False)
        for j, row in enumerate(data):
            x,y = float(row['xyz_lo_ppm']),float(row['sdf_lo_ppm'])
            assert (x-100)*(y-100) < 0
            ax.plot([x,y],[j,j],color=color,lw=1.45)
            ax.plot(x,j,'o',ms=4.65,mfc='white',mec=ink,mew=1.05)
            ax.plot(y,j,'o',ms=4.8,mfc=color,mec=color,mew=.55)
    handles = [Line2D([],[],color=ink,marker='o',ls='',ms=5,mfc=c,label=label)
               for c,label in [('white','Original'),(ink,'Stored')]]
    axes[1].legend(handles=handles,loc='upper center',ncol=2,frameon=False,handletextpad=.3,
                   handlelength=1,columnspacing=.8,borderaxespad=.3)
    fig.text(.53,.035,r'Largest normalized difference across $A$, $B$ and $C$ [ppm]',ha='center',fontsize=10.7)
    save(fig,'Figure-3','pairs')


def ratios():
    fig, axes = plt.subplots(1,2,figsize=(6.5,2.46),sharey=True)
    fig.subplots_adjust(left=.098,right=.98,top=.768,bottom=.23,wspace=.145)
    for ax,key,kind,title in zip(axes,'ab',('ordered','matched'),('By rank','By direction')):
        data = read(kind)
        assert len(data)==meta['ratios'][kind]
        panel(ax,key,f'{title}  ($n$ = {len(data):,})')
        percent_axis(ax,(.0005,2000),[.001,.01,.1,1,10,100,1000])
        for t in (1,10):
            ax.axvline(t,ls=dotted,lw=.85,color=gray,zorder=0)
        for k,label,color,style,width in [('observed','Observed',blue,'-',1.6),
              ('upper',r'Upper bound, $U$',ink,'-',1.6),('lower',r'Trial lower bound, $T$',red,short_dash,1.3)]:
            cdf(ax,[float(r[k]) for r in data],label,color,style,width)
            if k=='observed':
                ax.lines[-1].set(marker='o',ms=3.45,mfc='white',mew=.95,markevery=(len(data)//10,len(data)//5))
    axes[0].set_ylabel('Cumulative share [%]')
    fig.text(.53,.035,'Maximum relative ratio error [ppm]',ha='center',fontsize=10.7)
    legend(fig,axes[0],3)
    save(fig,'Figure-S1','ratios')


def graphical():
    result, = [r for r in read('totals') if int(r['ppm'])==10000]
    row = {k:int(v) for k,v in result.items()}
    assert row['open_flips']==row['flips']==row['gained']+row['lost']
    mm = 50/25.4
    mid = mm * 36
    fig = plt.figure(figsize=(mm,mm))
    ax = fig.add_axes([0,0,1,1], xlim=(0,2*mid), ylim=(2*mid,0))
    ax.axis('off')

    def text(x,y,label,size=10.5,color=ink,bold=False):
        ax.text(x,y,label,fontsize=size,color=color,ha='center',va='center',
                fontweight='bold' if bold else 'normal')

    def route(left,right,color,marker,layer):
        curve = Curve([(57,left),(72,left),(74,right),(88,right)],
                      [Curve.MOVETO,Curve.CURVE4,Curve.CURVE4,Curve.CURVE4])
        for width,paint,z in [(6,'white',layer),(2.4,color,layer+1)]:
            ax.add_patch(PathPatch(curve,fc='none',ec=paint,lw=width,zorder=z))
        ax.plot(57,left,marker,mfc='white',mec=color,ms=6,mew=1.6,zorder=layer+2)
        ax.add_patch(Polygon([(86,right-4),(94,right),(86,right+4)],fc=color,ec='none',zorder=layer+2))

    text(mid,10,'QM9 at 1% tolerance',11.6,bold=True)
    text(26,30,'Original')
    text(116,30,'4 places')
    text(26,49,'Match')
    text(26,88,'No match')
    route(49,88,red,'s',2)
    route(88,49,blue,'o',5)
    text(116,44,f"{row['gained']:,}",11.6,blue,True)
    text(116,56,'gained',10.2,blue)
    text(116,83,f"{row['lost']:,}",11.6,red,True)
    text(116,95,'lost',10.2,red)
    text(mid,116,f"{row['unresolved']:,} pairs to review",11.1,bold=True)
    text(mid,131,f"All {row['open_flips']:,} changes included",10.2)
    save(fig,'Graphical-abstract','graphical')


for draw in precision, distributions, pairs, ratios, graphical:
    draw()
report = dict(executed=datetime.now().astimezone().isoformat(), seed=None, version=meta['version'],
              script_sha256=sha(Path(__file__)), inputs=sha(inputs/'inputs.json'),
              input_sha256=meta['output_sha256'], numpy=np.__version__, matplotlib=mpl.__version__,
              pymupdf=pymupdf.VersionBind, caption_words=(len((base/'caption.txt').read_text('utf8').split()) if (base/'caption.txt').is_file() else None),
              assets=assets)
(args.output/'files.json').write_text(json.dumps(report, indent=2) + '\n','utf8')
