from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os
from matplotlib import font_manager
from PIL import Image,ImageOps,ImageDraw,ImageFont
from survival_core import km,logrank
from analyze_samstein import subset
R=Path(__file__).resolve().parents[1]
for f in Path('/usr/share/fonts/opentype/urw-base35').glob('NimbusSans-*.otf'):font_manager.fontManager.addfont(str(f))
plt.rcParams.update({'font.family':'Nimbus Sans','font.size':12,'font.weight':'bold','axes.labelweight':'bold','axes.linewidth':1.2,'pdf.fonttype':42,'ps.fonttype':42,'xtick.major.width':1.1,'ytick.major.width':1.1,'savefig.facecolor':'white'})
COLORS={0:'#5198B5',1:'#D97960'};manifest=[];riskrows=[]
def pf(p):return '< 0.0001' if p<.0001 else f'= {p:.3f}'
def export(fig,name,meta):
 for kind,ext,dpi in [('PDF','pdf',None),('PNG','png',300),('TIFF_600dpi','tiff',600)]:
  path=R/'figures'/kind/(name+'.'+ext);kwargs={'dpi':dpi} if dpi else {}
  if ext=='tiff':kwargs['pil_kwargs']={'compression':'tiff_lzw'}
  tmp=path.with_suffix(path.suffix+".tmp")
  with tmp.open("wb") as stream:
   fig.savefig(stream,format=ext,**kwargs);stream.flush();os.fsync(stream.fileno())
  tmp.replace(path)
 manifest.append(dict(file=name,**meta));plt.close(fig)
S=pd.read_csv(R/'data/Samstein.csv');C=pd.read_csv(R/'data/CHORD.csv')
sm=pd.read_csv(R/'statistics/Samstein_model_results.csv');cm=pd.read_csv(R/'statistics/CHORD_model_results.csv')
for cohort,D in [('Samstein',S),('CHORD',C)]:
 for cancer in ['CRC','Pancancer']:
  for definition in ['pLOF','MUT']:
   d=subset(D,definition,cancer);label='Five_cancers' if cohort=='CHORD' and cancer=='Pancancer' else cancer
   name=f'{cohort}_{label}_{definition}_KM';fig=plt.figure(figsize=(5.0,5.15));gs=fig.add_gridspec(2,1,height_ratios=[4,1.1],left=.18,right=.96,bottom=.07,top=.96,hspace=.27);ax=fig.add_subplot(gs[0]);ar=fig.add_subplot(gs[1],sharex=ax)
   xmax=int(np.ceil(d.SURVIVAL_MONTHS.max()/12)*12);ticks=np.arange(0,xmax+1,12 if xmax<=72 else 24)
   for g in [1,0]:
    a=d[d.variant.eq(g)];v=km(a.SURVIVAL_MONTHS,a.SURVIVAL_EVENT);times=np.r_[0,v[:,0]];surv=np.r_[1,v[:,1]];lo=np.r_[1,v[:,2]];hi=np.r_[1,v[:,3]]
    lab=definition if g else 'WT';ax.step(times,surv,where='post',lw=1.8,color=COLORS[g],label=f'{lab} (n = {len(a)})');ax.fill_between(times,lo,hi,step='post',color=COLORS[g],alpha=.13,lw=0);cen=v[v[:,6]>0];ax.plot(cen[:,0],cen[:,1],'+',ms=4,mew=.8,color=COLORS[g])
    y=.35 if g else -.45
    ar.text(-.085,y,lab,transform=ar.get_yaxis_transform(),ha='right',va='center',color=COLORS[g],fontsize=11)
    for t in ticks:
     n=int(a.SURVIVAL_MONTHS.ge(t).sum());ar.text(t,y,str(n),ha='center',va='center',color=COLORS[g],fontsize=11);riskrows.append(dict(figure=name,group=lab,month=t,at_risk=n))
   lr=logrank(d.SURVIVAL_MONTHS,d.SURVIVAL_EVENT,d.variant)
   if cohort=='Samstein':
    mode='Main_logTMB' if cancer=='Pancancer' else 'CRC_logTMB';mr=sm[(sm.cohort=='Samstein_verified')&(sm.cancer==cancer)&(sm.definition==definition)&(sm.model==mode)].iloc[0];modeltext='Adjusted P '+pf(mr.P);modeldesc='Cancer-stratified; age group, sex, ICI class, log2(TMB+1)' if cancer=='Pancancer' else 'Exploratory log2(TMB+1)-adjusted model; MSI-adjusted model is in the full results'
   else:
    mr=cm[(cm.cancer==cancer)&(cm.definition==definition)&(cm.model=='MSI_complete_case_logTMB')].iloc[0];modeltext='Adjusted P '+pf(mr.P)+f' (n = {int(mr.n)})';modeldesc='MSI-complete-case; log2(TMB+1), MSI'+('; cancer-stratified, sex, ICI class' if cancer=='Pancancer' else '')
   ax.text(.04,.07,'Log-rank P '+pf(lr)+'\n'+modeltext,transform=ax.transAxes,fontsize=12,linespacing=1.55,va='bottom')
   ax.set(xlim=(0,xmax),ylim=(0,1.025),xticks=ticks,yticks=[0,.25,.5,.75,1]);ax.set_xlabel('Time after ICI (months)',labelpad=6);ax.set_ylabel('Overall survival probability',labelpad=6);ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=11);ax.legend(loc='upper right',frameon=False,fontsize=10.5,handlelength=1.6,borderpad=.2)
   ar.set_ylim(-.95,1.25);ar.set_axis_off();ar.text(0,1.05,'Number at risk',ha='left',fontsize=11)
   for t in ticks:ar.text(t,-.95,str(t),ha='center',va='center',fontsize=10.5)
   export(fig,name,dict(cohort=cohort,population=label,definition=definition,n=len(d),variant_n=int(d.variant.sum()),variant_events=int(d.loc[d.variant.eq(1),'SURVIVAL_EVENT'].sum()),logrank_P=lr,adjusted_P=mr.P,adjusted_model_n=int(mr.n),adjusted_model=modeldesc))

A=pd.read_csv(R/'data/MSI.csv');fig,axes=plt.subplots(1,2,figsize=(7.7,3.5));fig.subplots_adjust(left=.1,right=.98,top=.87,bottom=.2,wspace=.38)
for ax,cohort,d in zip(axes,['Samstein','CHORD'],[A,C]):
 d=d[d['Cancer.Type'].eq('Colorectal Cancer')];tab=pd.crosstab(d.Group,d.MSI_group).reindex(index=['WT','other-MUT','pLOF'],columns=['MSS','MSI','Unknown'],fill_value=0);b=np.zeros(len(tab))
 for g,color in [('MSS','#B7C9D5'),('MSI','#D97960'),('Unknown','#E4E4E4')]:
  vals=tab[g].to_numpy()/tab.sum(axis=1).to_numpy();ax.bar(np.arange(len(tab)),vals,bottom=b,width=.65,label=g,color=color,edgecolor='white',lw=.8)
  for i,v in enumerate(vals):
   if tab[g].iloc[i]>0:ax.text(i,b[i]+v/2,str(tab[g].iloc[i]),ha='center',va='center',fontsize=11)
  b+=vals
 ax.set_xticks(range(len(tab)),['WT','other-MUT','pLOF']);ax.set_ylim(0,1);ax.set_yticks([0,.5,1],['0','50','100']);ax.set_ylabel('Patients (%)');ax.set_title(cohort,fontsize=13,fontweight='bold');ax.spines[['top','right']].set_visible(False)
handles,labels=axes[1].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.55,-.005),fontsize=11)
export(fig,'CRC_MSI_composition',dict(cohort='Both',population='CRC',definition='Three groups',adjusted_model='Counts within bars; Unknown includes indeterminate/unavailable MSI'))
pd.DataFrame(manifest).to_csv(R/'statistics/figure_manifest.csv',index=False);pd.DataFrame(riskrows).to_csv(R/'statistics/KM_risk_tables.csv',index=False)

for definition in ['pLOF','MUT']:
 names=[f'Samstein_CRC_{definition}_KM',f'Samstein_Pancancer_{definition}_KM',f'CHORD_CRC_{definition}_KM',f'CHORD_Five_cancers_{definition}_KM']
 font=ImageFont.truetype(font_manager.findfont(font_manager.FontProperties(family='sans-serif',weight='bold')),24);canvas=Image.new('RGB',(1200,1320),'white');draw=ImageDraw.Draw(canvas)
 for i,name in enumerate(names):
  im=Image.open(R/'figures/PNG'/f'{name}.png').convert('RGB');im.thumbnail((595,615));x=(i%2)*600;y=(i//2)*660;canvas.paste(im,(x,y+35));draw.text((x+20,y+7),name.replace('_KM','').replace('_',' '),font=font,fill='black')
 canvas.save(R/'figures'/f'Preview_{definition}.png')
print('Exported',len(manifest),'figures in PDF, PNG, 600 dpi TIFF')
