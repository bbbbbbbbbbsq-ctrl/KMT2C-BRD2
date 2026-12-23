from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import blended_transform_factory
ROOT=Path(__file__).resolve().parents[1]
BLUE='#5B8FA8';RED='#C26B51'
CAT={'Genomic':'#A8A29E','Checkpoint':'#C8A2B5','Activity':'#B8B58A','ESTIMATE':'#9BB0C1','Cell Composition':'#D4B896'}
CMAP=LinearSegmentedColormap.from_list('project',[BLUE,'white',RED])
DISPLAY_STRATA={'MSI-H':'MSI-H','MSS/MSI-L':'MSS'}
COHORT={c:pd.read_csv(ROOT/f'data/{c}.csv') for c in ['CRC','UCEC']}

def bh(vals):
 p=np.asarray(vals,float);out=np.full(len(p),np.nan);ix=np.where(np.isfinite(p))[0]
 if len(ix):
  order=ix[np.argsort(p[ix])];q=p[order]*len(ix)/np.arange(1,len(ix)+1);out[order]=np.minimum(1,np.minimum.accumulate(q[::-1])[::-1])
 return out

def stars(p):return '' if not np.isfinite(p) or p>=.05 else '***' if p<.001 else '**' if p<.01 else '*'

def features(c):
 table=pd.read_csv(ROOT.parents[2]/'data/F4/panels.csv')
 rows=table.loc[table.cancer.eq(c)&table.panel.isin(['A','B']),['Feature','column','method']]
 return list(rows.itertuples(index=False,name=None))

def bubble_data(c,d,mut):
 fs=features(c);rows=[];stats=[]
 for label,col,cat in fs:
  v=pd.to_numeric(d[col],errors='coerce');sd=v.std(ddof=1);z=(v-v.mean())/sd if sd>0 else v*0
  zr=d[['Status','Stratum']].copy();zr['Z']=z
  rr=[]
  for ms in ['MSI-H','MSS/MSI-L']:
   for status in ['WT',mut]:
    x=zr[(zr.Stratum==ms)&(zr.Status==status)].Z.dropna();rr.append(dict(cancer=c,Feature=label,column=col,Category=cat,Stratum=ms,Status=status,Mean_Z=x.mean(),n=len(x)))
  means=np.array([x['Mean_Z'] for x in rr]);finite=means[np.isfinite(means)];lo=min(finite) if len(finite) else 0;span=np.ptp(finite) if len(finite) else 0
  for r in rr:r['Size_Scaled']=(r['Mean_Z']-lo)/(span+1e-6) if np.isfinite(r['Mean_Z']) else np.nan
  rows+=rr
  for st in test(d,col):stats.append(dict(cancer=c,Feature=label,column=col,**st))
 st=pd.DataFrame(stats);st['q_BH']=st.groupby(['cancer','Stratum'])['p'].transform(lambda x:bh(x.to_numpy()))
 b=pd.DataFrame(rows);b=b.merge(st[['Feature','Stratum','p','q_BH']],on=['Feature','Stratum'],validate='many_to_one');b['star']=[stars(p) if g==mut else '' for p,g in zip(b.p,b.Status)]
 return b,st

def draw_bubble(fig,spec,c,b,mut,letter=None):
 ax=fig.add_subplot(spec);feat=list(dict.fromkeys(b.Feature));n=len(feat);lookup={x:i for i,x in enumerate(feat)}
 for _,r in b.iterrows():
  y=lookup[r.Feature];x=(0 if r.Stratum=='MSI-H' else 2)+(0 if r.Status=='WT' else 1)
  if np.isfinite(r.Mean_Z):
   ax.scatter(x,y,s=12+125*r.Size_Scaled,c=[r.Mean_Z],cmap=CMAP,norm=Normalize(-1,1),edgecolors='#555555',linewidth=.45,zorder=3)
   if r.star:ax.text(x,y+.09,r.star,ha='center',va='center',fontsize=8,zorder=4)
  else:ax.text(x,y,'×',ha='center',va='center',color='#999999',fontsize=9)
 high=DISPLAY_STRATA['MSI-H'];low=DISPLAY_STRATA['MSS/MSI-L'].replace('MSS/MSI-L','MSS/L')
 ax.set_yticks(range(n),feat,fontsize=9);ax.set_xticks(range(4),[f'{high}\nWT',f'{high}\n{mut}',f'{low}\nWT',f'{low}\n{mut}'],fontsize=9)
 ax.set_ylim(n-.5,-.7);ax.set_xlim(-.5,3.5);ax.axvline(1.5,color='#999999',ls='--',lw=.8);ax.tick_params(axis='both',length=2);ax.set_title(c,pad=9)
 ax.grid(axis='y',color='#EEEEEE',linewidth=.4);ax.set_axisbelow(True)
 fig.canvas.draw();renderer=fig.canvas.get_renderer()
 label_width=max(t.get_window_extent(renderer).width for t in ax.get_yticklabels())
 strip_x=-label_width/ax.get_window_extent(renderer).width-.065
 for i,f in enumerate(feat):
  cat=b[b.Feature==f].Category.iloc[0];ax.add_patch(Rectangle((strip_x,i-.5),.023,1,transform=blended_transform_factory(ax.transAxes,ax.transData),facecolor=CAT[cat],edgecolor='none',clip_on=False))
 if letter:ax.text(strip_x,1.035,letter,transform=ax.transAxes,fontsize=15,fontweight='bold')

 handles=[Patch(color=v,label=k) for k,v in CAT.items()];leg=ax.legend(handles=handles,title='Category',bbox_to_anchor=(1.03,1),loc='upper left',frameon=False,fontsize=7,title_fontsize=8,handlelength=1,borderaxespad=0);ax.add_artist(leg)
 sz=[ax.scatter([],[],s=12+125*v,c='white',edgecolors='#555555',linewidth=.45) for v in [0,.5,1]]
 ax.legend(sz,['Min','0.5','Max'],title='Row scale',bbox_to_anchor=(1.03,.59),loc='upper left',frameon=False,fontsize=7,title_fontsize=8,borderaxespad=0)
 cbax=ax.inset_axes([1.07,.05,.07,.23]);cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-1,1),cmap=CMAP),cax=cbax,ticks=[-1,0,1]);cb.ax.tick_params(labelsize=7,length=2);cbax.set_title('Mean Z',fontsize=8,pad=7)
 return ax
