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
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.dates as mdates
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.5,'axes.linewidth':0.8})
y1=prep(pd.read_pickle('y1.pkl')); y2=prep(pd.read_pickle('y2.pkl'))
COL=dict(wb_app='#0072B2',wb_inc='#0072B2',yc='#D55E00',rich='#009E73',wk='#E69F00')
LAB=dict(wb_app='Cumulative chill (from 21 Nov 2024 in A; 10 Nov 2025 in B)',wb_inc='Chill from frost inception (first hour ≤ −2.2 °C)',
         yc='Yazzetti and Clark (<7 °C, frost inception)',rich='Modified Richardson',wk='Warmund and Krumme')
seasons=[('A','Season 1 (2024–25)',y1,Y1,[('Exp. 1.1','2024-12-06'),('Exp. 1.2','2024-12-18')],['2024-11-15','2024-12-06','2024-12-18','2025-01-01','2025-02-01','2025-03-01']),
         ('B','Season 2 (2025–26)',y2,Y2,[('Exp. 2.1','2025-12-11'),('Exp. 2.2','2026-01-05')],['2025-11-15','2025-12-11','2026-01-05','2026-02-01','2026-03-01'])]
TL,TH=-16,31; CH=900   # left axis (deg C); right axis chill 0..CH mapped onto same height
k=(TH-TL)/CH
fig,axes=plt.subplots(2,1,figsize=(6.5,6.7)); fig.subplots_adjust(left=0.1,right=0.9,top=0.955,bottom=0.13,hspace=0.27)
summary=[]
for ax,(pl,title,d,P,coll,ticks) in zip(axes,seasons):
    m=models(d,P['start'],P['incept'],P['rs'])
    day=d.groupby(d.dt.dt.floor('D')).C.agg(['mean','min','max'])
    ax.axhspan(0,7.2,color='#EDEDED',zorder=0,lw=0)
    ax.fill_between(day.index+pd.Timedelta(hours=12),day['min'],day['max'],color='#DCDCDC',lw=0,zorder=1)
    ax.axhline(0,color='#777',lw=0.6,zorder=1.5)
    ax.plot(day.index+pd.Timedelta(hours=12),day['mean'],color='black',ls=(0,(3,2)),lw=1.0,zorder=3)
    for key in ['wb_app']:
        ax.plot(m.dt,m[key]*k+TL,color=COL[key],lw=1.5,zorder=4,solid_capstyle='round')
    row=[]
    for name,dd in coll:
        x=pd.Timestamp(dd)+pd.Timedelta(hours=8)
        ax.axvline(x,color='black',ls=(0,(3,2.5)),lw=0.8,zorder=2)
        v=int(m[m.dt<=x].wb_app.iloc[-1]); row.append((name,dd,v))
        ax.text(x-pd.Timedelta(hours=14),TH-0.6,f'{name}: {v} h',rotation=90,ha='right',va='top',fontsize=7.5,zorder=6,bbox=dict(fc='white',ec='none',alpha=0.85,pad=1.0))
    summary.append((title,row,{kk:float(m[kk].iloc[-1]) for kk in COL}))
    ax.set_ylim(TL,TH); ax.set_xlim(d.dt.min().floor('D'),d.dt.max().ceil('D'))
    ax.set_ylabel('Air temperature (°C)')
    ax.set_yticks(range(-15,31,5))
    ax.set_xticks([pd.Timestamp(t) for t in ticks]); ax.xaxis.set_major_formatter(mdates.DateFormatter('%-d %b'))
    ax.set_title(title,fontsize=9,pad=3)
    ax.text(-0.095,1.03,pl,transform=ax.transAxes,fontsize=12,fontweight='bold',va='bottom')
    for s in ('top',): ax.spines[s].set_visible(False)
    ax2=ax.secondary_yaxis('right',functions=(lambda t:(t-TL)/k,lambda c:c*k+TL))
    ax2.set_yticks(range(0,CH+1,100)); ax2.set_ylabel('Cumulative chill (h at 0 to 7.2 °C)',labelpad=4); ax2.spines['right'].set_linewidth(0.8)
    ax.spines['top'].set_visible(False)
h=[Line2D([],[],color='black',ls=(0,(3,2)),lw=1.0)]+[Line2D([],[],color=COL[kk],lw=1.5) for kk in ['wb_app']]
l=['Daily mean air temperature (left axis)']+[LAB[kk] for kk in ['wb_app']]
# order into two columns like the original
order=[0,1,2,3,4,5]
fig.legend(h+[Patch(fc='#EDEDED'),Patch(fc='#DCDCDC')],l+['Effective chilling window (0–7.2 °C)','Daily minimum–maximum range'],
           loc='lower center',bbox_to_anchor=(0.5,0.005),ncol=2,frameon=False,fontsize=7.0,handlelength=2.0,columnspacing=1.2,labelspacing=0.9)
fig.savefig('Fig_S1_Chill_GWAS_Collections.png',dpi=300)
for s in summary: print(s)
