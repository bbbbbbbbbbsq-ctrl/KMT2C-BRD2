from pathlib import Path
import io
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,LogNorm
from matplotlib.patches import Rectangle

ROOT=Path(__file__).resolve().parents[3]/'results'
settings=pd.read_csv(ROOT.parent/'settings.csv',index_col='key').value
t=pd.read_csv(ROOT/'F6_probability.csv.gz').head(int(settings.rank_display)).rename(columns={'UCEC_rank':'rank_UCEC','CRC_rank':'rank_CRC'})
rank=t[['rank_UCEC','rank_CRC']].to_numpy().T
if t.empty or t.Gene.duplicated().any() or not np.all(np.isfinite(rank) & (rank >= 1) & (rank == np.floor(rank))):
    raise ValueError('Expected distinct genes and positive integer ranks')
plt.rcParams.update({'font.family':'Nimbus Sans','font.weight':'bold','axes.labelweight':'bold','font.size':13,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none'})
fig,ax=plt.subplots(figsize=(12.5,4.75))
fig.subplots_adjust(left=.077,right=.99,bottom=.26,top=.81)
cmap=LinearSegmentedColormap.from_list('rank_blue',['#1D526A','#6F9AAE','#BFD2DD','#F0F5F8'])
im=ax.imshow(rank,cmap=cmap,norm=LogNorm(vmin=1,vmax=rank.max()),aspect='auto',interpolation='nearest')
ax.set_xticks(np.arange(len(t)),t.Gene,rotation=90,fontsize=12.5)
ax.set_yticks([0,1],['UCEC','CRC'],fontsize=16)
ax.tick_params(axis='both',length=0,pad=9)
brd2 = np.flatnonzero(t.Gene.str.upper().str.strip().eq('BRD2'))
if len(brd2) != 1:
    raise ValueError('Expected one BRD2 row in the candidate table')
column = int(brd2[0])
ax.get_xticklabels()[column].set_color('#BD5B42')
for spine in ax.spines.values():spine.set_visible(False)
for x in np.arange(-.5,len(t),1):ax.axvline(x,color='white',lw=1.3)
ax.axhline(.5,color='white',lw=2)
for i in range(len(rank)):
    for j in range(len(t)):
        color='white' if im.norm(rank[i,j])<.5 else '#23313A'
        ax.text(j,i,str(int(rank[i,j])),ha='center',va='center',fontsize=13,color=color)
ax.add_patch(Rectangle((column-.49,-.49),.98,1.98,fill=False,edgecolor='#BD5B42',lw=2,clip_on=False))
cax=fig.add_axes([.763,.91,.21,.035])
ticks=np.unique(np.r_[10**np.arange(int(np.log10(rank.max()))+1),rank.max()]).astype(int)
cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=ticks)
cb.ax.set_xticks(ticks,labels=[str(v) for v in ticks],fontsize=11)
cb.ax.minorticks_off();cb.ax.tick_params(length=0,pad=3);cb.outline.set_visible(False)
fig.text(.739,.927,'Effect rank',ha='right',va='center',fontsize=12)
for fmt in ['png','pdf','svg','tiff']:
    b=io.BytesIO();kw={'pil_kwargs':{'compression':'tiff_lzw'}} if fmt=='tiff' else {}
    fig.savefig(b,format=fmt,dpi=int(settings.render_dpi) if fmt=='tiff' else 240,facecolor='white',**kw)
    (ROOT/f'Fig6_CD_Top25_rank_heatmap.{fmt}').write_bytes(b.getvalue())
plt.close(fig)
