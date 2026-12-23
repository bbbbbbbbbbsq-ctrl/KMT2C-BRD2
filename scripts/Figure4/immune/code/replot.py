from pathlib import Path
import json, hashlib
from io import BytesIO
from PIL import Image
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import bubble_utils as bu

ROOT=Path(__file__).resolve().parents[1]
plt.rcParams.update({'font.family':'Nimbus Sans','font.weight':'bold','axes.labelweight':'bold',
 'axes.titleweight':'bold','axes.titlesize':12,'axes.labelsize':11,'xtick.labelsize':10,
 'ytick.labelsize':10,'pdf.fonttype':42,'axes.linewidth':.8,'savefig.facecolor':'white'})
mapping_file = ROOT.parents[2]/'data/F4/panels.csv'
panel_map = pd.read_csv(mapping_file)
units = pd.read_csv(ROOT.parents[2]/'data/annotations/panel_units.csv')
PANELS = list(panel_map.merge(units,on='panel',validate='many_to_one').itertuples(index=False,name=None))
bu.CAT={'Genomic':'#A8A29E','Presentation':'#B9C6A8','Activity':'#B8B58A','Checkpoint':'#C8A2B5','Composite':'#9BB0C1'}

def write(df,name):
 df.to_csv(ROOT/'statistics'/name,index=False,encoding='utf-8-sig',na_rep='NA',float_format='%.15g')

def selected(c,group='Group',mut='pLOF'):
 d=bu.COHORT[c].copy()
 d['Status']=d[group]
 d['Stratum']=d.MSI
 return d[d.Status.isin(['WT',mut]) & d.Stratum.isin(['MSI-H','MSS/MSI-L'])].copy()

def test(d,col):
 rows=[]
 for ms in ['MSI-H','MSS/MSI-L']:
  a=pd.to_numeric(d.loc[(d.Stratum==ms)&(d.Status=='WT'),col],errors='coerce').dropna().to_numpy()
  b=pd.to_numeric(d.loc[(d.Stratum==ms)&(d.Status!='WT'),col],errors='coerce').dropna().to_numpy()
  p=u=np.nan
  if min(len(a),len(b))>=2:
   u,p=mannwhitneyu(b,a,alternative='two-sided',method='asymptotic',use_continuity=True)
  rows.append(dict(Stratum=ms,n_WT=len(a),n_variant=len(b),median_WT=np.median(a) if len(a) else np.nan,
    median_variant=np.median(b) if len(b) else np.nan,p=p,
    rank_biserial_variant_minus_WT=2*u/(len(a)*len(b))-1 if min(len(a),len(b)) else np.nan))
 return rows
bu.test=test

def save(fig,name):
 fig.savefig(ROOT/'panels/PDF'/f'{name}.pdf')
 fig.savefig(ROOT/'panels/PNG'/f'{name}.png',dpi=200)

 buf=BytesIO()
 fig.savefig(buf,format='tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
 buf.seek(0)
 with Image.open(buf) as im:im.load()
 (ROOT/'panels/TIFF_600dpi'/f'{name}.tiff').write_bytes(buf.getvalue())
 plt.close(fig)

def number(v):
 return '<0.001' if v<.001 else f'= {v:.3f}'

def p_symbol(p):
 if p < .0001:return '****'
 if p < .001:return '***'
 if p < .01:return '**'
 if p < .05:return '*'
 if p < .10:return '†'
 return 'ns'

def boxes(panel,d,stats):
 from matplotlib.patches import Rectangle
 from matplotlib.ticker import MaxNLocator
 letter,c,title,col,method,unit=panel
 d=d.copy()
 if col=='PanImmune__SNV_neoantigen_count':d[col]=np.log10(1+pd.to_numeric(d[col],errors='coerce'))
 fig,axes=plt.subplots(1,2,figsize=(3.9,3.55),sharey=True)
 fig.subplots_adjust(left=.22,right=.98,bottom=.12,top=.90,wspace=.055)
 vals=pd.to_numeric(d[col],errors='coerce').dropna()
 lo,hi=vals.min(),vals.max();span=hi-lo if hi>lo else 1
 labels={'C':'SNV neoantigen burden\nlog10(1 + count)','D':'IFN-γ response score',
 'E':'Activated dendritic cells\n(xCell score)','F':'CD8 T cells\n(TIMER score)',
 'G':'SNV neoantigen burden\nlog10(1 + count)','H':'CD8 T cells\n(CIBERSORT fraction)',
 'I':'Cytotoxic lymphocytes\n(MCPcounter score)','J':'ICR activation score'}
 for i,(ax,ms) in enumerate(zip(axes,['MSI-H','MSS/MSI-L'])):
  for x,status in enumerate(['WT','pLOF']):
   v=pd.to_numeric(d.loc[(d.Stratum==ms)&(d.Status==status),col],errors='coerce').dropna().to_numpy()
   color=bu.BLUE if status=='WT' else bu.RED
   ax.scatter(np.full(v.shape,x),v,s=7,color=color,alpha=.5,edgecolors='none',zorder=2)
   if len(v):
    bp=ax.boxplot([v],positions=[x],widths=.5,showfliers=False,patch_artist=True,
      medianprops={'color':'#222222','linewidth':1.2},boxprops={'linewidth':.9},
      whiskerprops={'linewidth':.8},capprops={'linewidth':.8})
    bp['boxes'][0].set(facecolor=color,alpha=.65)
  st=stats[(stats.panel==letter)&(stats.Stratum==ms)].iloc[0]
  ax.set_xticks([0,1],['WT','pLOF'],fontsize=13,fontweight='bold')
  ax.set_xlim(-.6,1.6);ax.set_ylim(lo-.055*span,hi+.32*span)
  y=hi+.14*span
  ax.plot([0,0,1,1],[y-.02*span,y,y,y-.02*span],color='#333333',lw=.9)
  ax.text(.5,y+.018*span,p_symbol(st.p),ha='center',va='bottom',fontsize=16,fontweight='bold')
  ax.add_patch(Rectangle((0,1),1,.082,transform=ax.transAxes,clip_on=False,facecolor='white',edgecolor='#333333',lw=.9))
  ax.text(.5,1.041,'MSS' if ms=='MSS/MSI-L' else ms,transform=ax.transAxes,ha='center',va='center',fontsize=12,fontweight='bold')
  for sp in ax.spines.values():sp.set_visible(True);sp.set_linewidth(.9)
  ax.tick_params(length=2.5,pad=3,labelsize=11)
  if i:ax.tick_params(axis='y',left=False)
  ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
 axes[0].set_ylabel(labels[letter],labelpad=5,fontsize=12,fontweight='bold')
 slug={'C':'SNV_neoantigen','D':'IFNg','E':'Activated_DC','F':'CD8_T_TIMER','G':'SNV_neoantigen','H':'CD8_T_CIBERSORT','I':'Cytotoxic_lymphocytes','J':'ICR_activation'}[letter]
 save(fig,f'{letter}_{c}_{slug}')

def get_stats(data):
 rows=[];long=[]
 for letter,c,title,col,method,unit in PANELS:
  rows.extend(dict(panel=letter,cancer=c,Feature=title,column=col,method=method,**r) for r in test(data[c],col))
  d=data[c][['ID','Status','Stratum',col]].rename(columns={col:'Value'})
  d.insert(0,'panel',letter);d.insert(1,'cancer',c);d.insert(2,'Feature',title);long.append(d)
 stats=pd.DataFrame(rows)

 scan=pd.read_csv(ROOT/'statistics/all_candidate_results.csv')
 if set(pd.concat([d.Status for d in data.values()]).unique()) <= {'WT','pLOF'}:
  stats=stats.merge(scan[['cancer','Stratum','column','p','q_all_candidates_in_stratum','q_all_candidates_in_cancer','q_entire_screen']],on=['cancer','Stratum','column'],validate='one_to_one',suffixes=('','_screen'))
  assert np.allclose(stats.p,stats.p_screen,rtol=1e-10,atol=1e-14)
  stats=stats.drop(columns='p_screen').rename(columns={'q_all_candidates_in_stratum':'q_screen_stratum'})
 else:
  stats['q_screen_stratum']=np.nan

 return stats,pd.concat(long)

def main():
 for p in ['panels/PDF','panels/PNG','panels/TIFF_600dpi','statistics']:(ROOT/p).mkdir(parents=True,exist_ok=True)
 data={c:selected(c) for c in ['UCEC','CRC']}
 stats,long=get_stats(data);write(stats,'C_J_pLOF_statistics.csv');write(long,'C_J_pLOF_patient_values.csv')
 sens,_=get_stats({c:selected(c,'Broad','MUT') for c in ['UCEC','CRC']});write(sens,'C_J_all_MUT_sensitivity_statistics.csv')
 for panel in PANELS:boxes(panel,data[panel[1]],stats)
 all_bubbles=[];mapping=[]
 for letter,c in [('A','UCEC'),('B','CRC')]:
  b,st=bu.bubble_data(c,data[c],'pLOF')
  b['star']=''
  fig=plt.figure(figsize=(7.8,6.4))
  gs=fig.add_gridspec(1,1,left=.40,right=.77,bottom=.13,top=.91)
  ax=bu.draw_bubble(fig,gs[0],c,b,'pLOF')
  ax.tick_params(axis='y',labelsize=9)
  fig.text(.5,.023,'Descriptive landscape; x: unavailable',ha='center',fontsize=9,weight='bold')
  save(fig,f'{letter}_{c}_immune_landscape')
  st.insert(0,'panel',letter)
  screen=pd.read_csv(ROOT/'statistics/all_candidate_results.csv')
  st=st.merge(screen[['cancer','Stratum','column','q_all_candidates_in_stratum','q_entire_screen']],on=['cancer','Stratum','column'],validate='one_to_one')
  st=st.rename(columns={'q_BH':'q_BH_12_descriptive_family'})
  all_bubbles.append(st);write(b,f'{letter}_{c}_bubble_values.csv')
  mapping.extend(dict(panel=letter,cancer=c,Feature=title,column=col,method=cat) for title,col,cat in bu.features(c))
 write(pd.concat(all_bubbles),'A_B_pLOF_statistics.csv')
 mapping.extend(dict(panel=l,cancer=c,Feature=t,column=col,method=m) for l,c,t,col,m,u in PANELS)
 write(pd.DataFrame(mapping),'panels.csv')
 (ROOT/'data/input_sha256.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'data').glob('*.csv')},indent=2))
 print(stats[['panel','cancer','Stratum','n_WT','n_variant','p','q_screen_stratum']].to_string(index=False),flush=True)

if __name__=='__main__':main()
