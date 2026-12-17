import pandas as pd, numpy as np
def prep(d):
    d=d.copy(); d['C']=np.round((d['F'].astype(float)-32)*5/9,9); return d.reset_index(drop=True)
def utah(t): return np.select([t<1.4,t<=2.4,t<=9.1,t<=12.4,t<=15.9,t<=18],[0,0.5,1,0.5,0,-0.5],-1.0)
def wkw(t):  return np.select([t<0,t<=9.1,t<=12.4,t<=15.9,t<=18],[0,1,0.5,0,-0.5],-1.0)
def models(d,start,incept,rich_start):
    t=d.C.values; dt=d.dt
    on_app=(dt>=start).values; on_inc=(dt>=incept).values; on_r=(dt>=rich_start).values
    return pd.DataFrame({'dt':dt,
      'wb_app':np.cumsum(((t>=0)&(t<=7.2))&on_app),
      'wb_inc':np.cumsum(((t>=0)&(t<=7.2))&on_inc),
      'yc':np.cumsum((t<7)&on_inc),
      'rich':np.cumsum(utah(t)*on_r),
      'wk':np.cumsum(wkw(t)*on_inc)})
T=pd.Timestamp
Y1=dict(start=T('2024-11-21 04:00'),incept=T('2024-12-03 01:00'),rs=T('2024-11-20'))
Y2=dict(start=T('2025-11-10 03:00'),incept=T('2025-11-30 05:00'),rs=T('2025-11-22'))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.dates as mdates
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.5,'axes.linewidth':0.8})
y1=prep(pd.read_pickle('/tmp/w2/y1.pkl')); y2=prep(pd.read_pickle('/tmp/w2/y2.pkl'))
KEYS=['wb_inc','yc','rich','wk']
COL=dict(wb_inc='#0072B2',yc='#D55E00',rich='#009E73',wk='#E69F00')
LS=dict(wb_inc='-',yc=(0,(5,2)),rich=(0,(1,1.4)),wk=(0,(5,1.5,1,1.5)))
LAB=dict(wb_inc='Modified Weinberger (h)',yc='Yazzetti and Clark (h)',rich='Modified Richardson (units)',wk='Warmund and Krumme (units)')
seasons=[('A','Season 1 (2024–25)',y1,Y1,[('Exp. 1.1','2024-12-06'),('Exp. 1.2','2024-12-18')],['2024-11-15','2024-12-06','2024-12-18','2025-01-01','2025-02-01','2025-03-01']),
         ('B','Season 2 (2025–26)',y2,Y2,[('Exp. 2.1','2025-12-11'),('Exp. 2.2','2026-01-05')],['2025-11-15','2025-12-11','2026-01-05','2026-02-01','2026-03-01'])]
TL,TH=-16,31; CH=1200
k=(TH-TL)/CH
fig,axes=plt.subplots(2,1,figsize=(6.5,7.0)); fig.subplots_adjust(left=0.1,right=0.9,top=0.955,bottom=0.15,hspace=0.27)
for ax,(pl,title,d,P,coll,ticks) in zip(axes,seasons):
    m=models(d,P['start'],P['incept'],P['rs'])
    day=d.groupby(d.dt.dt.floor('D')).C.agg(['mean','min','max'])
    ax.axhspan(0,7.2,color='#EDEDED',zorder=0,lw=0)
    ax.fill_between(day.index+pd.Timedelta(hours=12),day['min'],day['max'],color='#DCDCDC',lw=0,zorder=1)
    ax.axhline(0,color='#777',lw=0.6,zorder=1.5)
    ax.plot(day.index+pd.Timedelta(hours=12),day['mean'],color='#404040',lw=0.8,zorder=3)
    for key in KEYS:
        ax.plot(m.dt,m[key]*k+TL,color=COL[key],ls=LS[key],lw=1.6,zorder=4)
    for name,dd in coll:
        x=pd.Timestamp(dd)+pd.Timedelta(hours=8)
        ax.axvline(x,color='black',lw=0.7,zorder=2)
        ax.text(x-pd.Timedelta(hours=14),TH-0.6,name,rotation=90,ha='right',va='top',fontsize=7.5,zorder=6,bbox=dict(fc='white',ec='none',alpha=0.85,pad=1.0))
    ax.set_ylim(TL,TH); ax.set_xlim(d.dt.min().floor('D'),d.dt.max().ceil('D'))
    ax.set_ylabel('Air temperature (°C)'); ax.set_yticks(range(-15,31,5))
    ax.set_xticks([pd.Timestamp(t) for t in ticks]); ax.xaxis.set_major_formatter(mdates.DateFormatter('%-d %b'))
    ax.set_title(title,fontsize=9,pad=3)
    ax.text(-0.095,1.03,pl,transform=ax.transAxes,fontsize=12,fontweight='bold',va='bottom')
    ax.spines['top'].set_visible(False)
    ax2=ax.secondary_yaxis('right',functions=(lambda t:(t-TL)/k,lambda c:c*k+TL))
    ax2.set_yticks(range(0,CH+1,200)); ax2.set_ylabel('Cumulative chill (h or chill units)',labelpad=4); ax2.spines['right'].set_linewidth(0.8)
h=[Line2D([],[],color='#404040',lw=0.8)]+[Line2D([],[],color=COL[kk],ls=LS[kk],lw=1.6) for kk in KEYS]+[Patch(fc='#EDEDED'),Patch(fc='#DCDCDC')]
l=['Daily mean air temperature (left axis)']+[LAB[kk] for kk in KEYS]+['Effective chilling window (0–7.2 °C)','Daily minimum–maximum range']
fig.legend(h,l,loc='lower center',bbox_to_anchor=(0.5,0.005),ncol=2,frameon=False,fontsize=7.0,handlelength=2.6,columnspacing=1.4,labelspacing=0.7)
fig.savefig('/tmp/t3/Fig1_ChillModels_v23.png',dpi=300)
print('ok')
