import re, csv
from Bio import Phylo
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D


import numpy as np
from matplotlib.path import Path
from shapely.geometry import Polygon, Point
from shapely.ops import unary_union
BOX=[(-1.25,-1.25),(1.25,1.25)]
def _P(geoms):
    verts=[];codes=[]
    for g in geoms:
        polys=list(g.geoms) if hasattr(g,'geoms') else [g]
        for pg in polys:
            c=list(pg.exterior.coords); verts+=c; codes+=[Path.MOVETO]+[Path.LINETO]*(len(c)-2)+[Path.CLOSEPOLY]
    for v in BOX: verts.append(v); codes.append(Path.MOVETO)
    return Path(np.array(verts),codes)
C=lambda x,y,r: Point(x,y).buffer(r,resolution=24)
def leaf(x,y,ang,L=0.42,W=0.16):
    t=np.linspace(0,np.pi,20); px=np.r_[L*(1-np.cos(t))/2, (L*(1-np.cos(t))/2)[::-1]]; py=np.r_[W*np.sin(t),-W*np.sin(t)[::-1]]
    ca,sa=np.cos(ang),np.sin(ang); return Polygon(np.c_[x+px*ca-py*sa, y+px*sa+py*ca])
def stem(x0,y0,x1,y1,w=0.06): return Polygon([(x0-w,y0),(x0+w,y0),(x1+w,y1),(x1-w,y1)])
def calyx(y=0.78):
    return unary_union([leaf(0,y,a,0.45,0.13) for a in np.radians([25,70,110,155])])
# bodies
drup=[(-0.26,0.42),(0.26,0.42),(-0.5,0.0),(0,0.0),(0.5,0.0),(-0.26,-0.42),(0.26,-0.42),(0,-0.8)]
BB_body=_P([C(x,y,0.27) for x,y in drup]); BB_acc=_P([calyx(0.62)])
yy=np.linspace(-0.95,0.45,40); ww=0.8*((yy+0.95)/1.4)**0.55
top=np.linspace(np.pi,0,30)
SB=Polygon(np.r_[np.c_[ww[::-1],yy[::-1]], np.c_[-ww,yy][1:], np.c_[0.8*np.cos(top),0.45+0.2*np.sin(top)][1:-1]]).buffer(0)
seeds=[C(x,y,0.06) for x,y in [(-0.4,0.25),(0,0.3),(0.4,0.25),(-0.2,-0.05),(0.2,-0.05),(0,-0.4)]]
SB_body=_P([SB.difference(unary_union(seeds))]); SB_acc=_P([unary_union([leaf(0,0.6,a,0.55,0.15) for a in np.radians([5,50,90,130,175])])])
th=np.linspace(0,2*np.pi,120); rr=0.82*(1-0.2*np.exp(-((((th-np.pi/2+np.pi)%(2*np.pi))-np.pi)/0.28)**2))*(1-0.06*np.exp(-((((th+np.pi/2+np.pi)%(2*np.pi))-np.pi)/0.3)**2))
APL=Polygon(np.c_[rr*np.cos(th)*1.05,rr*np.sin(th)]).buffer(0)
AP_body=_P([APL]); AP_acc=_P([stem(0,0.6,0.08,1.05),leaf(0.08,0.9,np.radians(20),0.5,0.17)])
PR_body=_P([unary_union([C(0,-0.42,0.6),C(0,0.25,0.36),Polygon([(-0.5,-0.3),(0.5,-0.3),(0.3,0.3),(-0.3,0.3)])])]); PR_acc=_P([stem(0,0.55,0.06,0.98),leaf(0.06,0.85,np.radians(25),0.45,0.15)])
PE_body=_P([unary_union([C(-0.12,-0.05,0.74),C(0.12,-0.05,0.74)])]); PE_acc=_P([leaf(0.0,0.62,np.radians(35),0.6,0.2)])
a_=np.linspace(np.pi/2,np.pi/2+2*np.pi,11)[:-1]; r_=np.where(np.arange(10)%2==0,1.0,0.42)
ST_body=_P([Polygon(np.c_[r_*np.cos(a_),r_*np.sin(a_)])]); 
BODY={'Hillquist':BB_body,'ulmifolius':BB_body,'black_raspberry':BB_body,'strawberry_vesca':SB_body,'apple_GDDH13':AP_body,'pear':PR_body,'peach':PE_body,'REF':ST_body}
ACC={'Hillquist':BB_acc,'ulmifolius':BB_acc,'black_raspberry':BB_acc,'strawberry_vesca':SB_acc,'apple_GDDH13':AP_acc,'pear':PR_acc,'peach':PE_acc,'REF':None}
ACCOL={'apple_GDDH13':'#3B7D23','pear':'#3B7D23','peach':'#3B7D23'}
MK=BODY

tr = Phylo.read('/tmp/s6/rooted.tree', 'newick')
tips = [t.name for t in tr.get_terminals()]
ap1 = [t for t in tr.get_terminals() if 'AP1' in t.name][0]
tr.ladderize(reverse=True)
CAND = {'Ruarg.5G342100', 'Ruarg.5G342200'}
CL = [r['gene'] for r in csv.DictReader(open('/tmp/t3/tree/SVP_DAM_cluster_by_species.csv'))]
RA05 = set(CL) | {'Ruarg.5G341900', 'Ruarg.5G342000'} | CAND
KNOWN = {'Prupe.1G531700'}
sp_of = lambda n: n.split('|')[0]
id_of = lambda n: n.split('|', 1)[1] if '|' in n else n
anch = [t for t in tr.get_terminals() if id_of(t.name) in CAND or (sp_of(t.name) == 'REF' and re.search('AT2G22540|SVP', t.name))]
mrca = tr.common_ancestor(anch)
clade = set(t.name for t in mrca.get_terminals())
print('tips', len(tips), 'clade', len(clade), 'clade non-ref', sum(1 for c in clade if sp_of(c) != 'REF'))

REFLAB = {'AT2G22540_SVP': 'AtSVP', 'CAB79364.1_MADS-box_protein_AGL24_Arabidopsis_thaliana': 'AtAGL24',
          'OAP14244.1_AP1_Arabidopsis_thaliana': 'AtAP1', 'OAP11267.1_SOC1_Arabidopsis_thaliana': 'AtSOC1',
          'AKM27770.1_SVP-like_protein_Prunus_pseudocerasus': 'PpsSVP-like'}
def label(n):
    s, i = sp_of(n), id_of(n)
    if s == 'REF': return REFLAB.get(i, i)
    if s == 'pear': return i.replace('drPyrComm.bdh.v2.1a1.', 'Pcom.')
    return i
SPCOL = {'Hillquist': '#D55E00', 'ulmifolius': '#0072B2', 'black_raspberry': '#F0E442', 'strawberry_vesca': '#CC79A7',
         'apple_GDDH13': '#009E73', 'pear': '#56B4E9', 'peach': '#E69F00', 'REF': '#7F7F7F'}
SPNM = {'Hillquist': "R. argutus ‘Hillquist’", 'ulmifolius': 'R. ulmifolius', 'black_raspberry': 'R. occidentalis',
        'strawberry_vesca': 'F. vesca', 'apple_GDDH13': 'M. domestica', 'pear': 'P. communis', 'peach': 'P. persica', 'REF': 'Reference protein'}

# coordinates: clade tips get more room so their labels never overlap
term = tr.get_terminals()
y = {}; cur = 0.0
for t in term:
    step = 2.15 if t.name in clade else 0.45
    cur += step; y[t] = cur
depths = tr.depths()
if not max(depths.values()): depths = tr.depths(unit_branch_lengths=True)
def sety(c):
    if c.is_terminal(): return y[c]
    ys = [sety(k) for k in c.clades]; y[c] = (min(ys) + max(ys)) / 2; return y[c]
sety(tr.root)
xmax = max(depths[t] for t in term)
H = cur
fig, ax = plt.subplots(figsize=(7.0, 9.6))
fig.subplots_adjust(left=0.01, right=0.99, top=0.985, bottom=0.03)
# clade band
cy = [y[t] for t in term if t.name in clade]
ax.add_patch(Rectangle((depths[mrca] - 0.01, min(cy) - 0.6), 10, max(cy) - min(cy) + 1.2, color='#0072B2', alpha=0.08, lw=0, zorder=0))
# edges
for c in tr.find_clades(order='preorder'):
    for k in c.clades:
        ax.plot([depths[c], depths[c]], [y[c], y[k]], color='0.25', lw=0.55, solid_capstyle='butt')
        ax.plot([depths[c], depths[k]], [y[k], y[k]], color='0.25', lw=0.55, solid_capstyle='butt')
# bootstrap dots
for c in tr.get_nonterminals():
    s = c.confidence
    if s is None: continue
    s = s * 100 if s <= 1 else s
    if s >= 90: ax.plot(depths[c], y[c], 'o', ms=1.9, color='0.1', zorder=4)
    elif s >= 70: ax.plot(depths[c], y[c], 'o', ms=1.9, mfc='white', mec='0.1', mew=0.5, zorder=4)
xlab = xmax + 0.07; xtile = xmax + 0.035
labx_end = 0
for t in term:
    s, i = sp_of(t.name), id_of(t.name)
    inC = t.name in clade
    sz = 0.8 if inC else 0.34
    msz=8.4
    show = inC or s == 'REF' or i in KNOWN or i in RA05
    if show: ax.plot([xtile], [y[t]], marker=BODY[s], ms=msz, mfc=SPCOL[s], mec='0.2', mew=0.3, ls='', zorder=3)
    if show and ACC[s] is not None: ax.plot([xtile], [y[t]], marker=ACC[s], ms=msz, mfc=ACCOL.get(s,'#2E7D32'), mec='0.2', mew=0.2, ls='', zorder=4)
    if inC or s == 'REF' or i in KNOWN or i in RA05: ax.plot([depths[t], xtile - 0.03], [y[t], y[t]], color='0.75', lw=0.3, ls=':', zorder=1)
    if inC or s == 'REF' or i in KNOWN or i in RA05:
        bold = i in RA05 or i in KNOWN or s == 'REF'
        col = '#B03A00' if i in CAND else 'black'
        txt = label(t.name) + ('  (PpDAM6)' if i in KNOWN else '') + ('  (candidate)' if i in CAND else '')
        ax.text(xlab, y[t], txt, fontsize=7.0 if inC else 5.5, va='center', ha='left',
                fontweight='bold' if bold else 'normal', color=col, zorder=5)
ax.text(xlab + 0.47, (min(cy) + max(cy)) / 2, 'SVP/DAM-like clade', rotation=-90, va='center', ha='center', fontsize=7.5, color='#0072B2', fontweight='bold')
ax.plot([xlab + 0.44] * 2, [min(cy) - 0.4, max(cy) + 0.4], color='#0072B2', lw=1.2)
# scale bar
ax.plot([0.04, 0.14], [62, 62], color='k', lw=1); ax.text(0.04, 65, '0.1 substitutions per site', ha='left', va='top', fontsize=6)
# legend
from matplotlib.legend_handler import HandlerTuple
hs=[]; labs=[]
for k in SPCOL:
    h1=Line2D([0],[0],marker=BODY[k],ls='',ms=17,mfc=SPCOL[k],mec='0.2',mew=0.4)
    hh=(h1,Line2D([0],[0],marker=ACC[k],ls='',ms=17,mfc=ACCOL.get(k,'#2E7D32'),mec='0.2',mew=0.3)) if ACC[k] is not None else (h1,)
    hs.append(hh); labs.append(SPNM[k])
hs += [(Line2D([0], [0], marker='o', ls='', ms=3.5, color='0.1'),), (Line2D([0], [0], marker='o', ls='', ms=3.5, mfc='white', mec='0.1'),)]; labs += ['Bootstrap ≥ 90%', 'Bootstrap 70% to 89%']
leg = ax.legend(hs, labs, handler_map={tuple: HandlerTuple(ndivide=1, pad=0.0)}, loc='upper left', bbox_to_anchor=(0.0, 0.995), fontsize=7.5, frameon=False, handletextpad=0.8, labelspacing=1.1, handlelength=2.2)
for tx in leg.get_texts():
    if tx.get_text().startswith(('R.', 'F.', 'M.', 'P.')): tx.set_style('italic')
ax.set_xlim(-0.01, xlab + 0.52); ax.set_ylim(H + 4, -1)
ax.axis('off')
for ext in ('png', 'pdf'):
    fig.savefig(f'/tmp/s6/FigS6_v7.{ext}', dpi=400)
print('xmax', xmax, 'H', H)
