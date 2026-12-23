from pathlib import Path
import numpy as np,pandas as pd
from survival_core import Cox
from analyze_samstein import subset,design
R=Path(__file__).resolve().parents[1]; W=R.parent
D=pd.read_csv(R/'data/Samstein.csv')
S=pd.read_csv(R/'sources/public/chord_sample.tsv',sep='\t',comment='#')
RAW=pd.read_csv(R/'sources/Samstein_raw/data_clinical_sample.txt',sep='\t',comment='#')
D=D.merge(RAW[['SAMPLE_ID','TMB_NONSYNONYMOUS']],left_on='Sample.ID',right_on='SAMPLE_ID',validate='one_to_one').drop(columns='SAMPLE_ID')
D=D.merge(S[['SAMPLE_ID','CANCER_TYPE','MSI_TYPE','MSI_SCORE']],left_on='Sample.ID',right_on='SAMPLE_ID',how='left',validate='one_to_one')
D['MSI_source']='MSK-CHORD exact sample match';D['cancer_annotation_matches']=D['Cancer.Type'].eq(D.CANCER_TYPE)
D['MSI_known']=D.MSI_TYPE.isin(['Stable','Instable'])&D.cancer_annotation_matches
D['MSI_group']=np.where(D.MSI_known,np.where(D.MSI_TYPE.eq('Instable'),'MSI','MSS'),'Unknown')
D.to_csv(R/'data/MSI.csv',index=False)
D.groupby(['Cancer.Type','Group','MSI_group']).agg(n=('Sample.ID','size'),events=('SURVIVAL_EVENT','sum')).reset_index().to_csv(R/'statistics/Samstein_MSI_group_counts.csv',index=False)
D[['Sample.ID','TMB','TMB_NONSYNONYMOUS']].assign(difference=D.TMB-D.TMB_NONSYNONYMOUS).to_csv(R/'statistics/Samstein_TMB_source_comparison.csv',index=False)
rows=[]
for definition in ['pLOF','MUT']:
 for cancer in ['Pancancer','CRC']:
  d=subset(D,definition,cancer)
  specs=['Public_TMB_log','MSI_complete_case_logTMB','MSI_complete_case_only']
  for spec in specs:
   a=d.copy()
   if spec.startswith('MSI_'):a=a[a.MSI_known].copy()
   if spec=='Public_TMB_log':a['TMB']=a.TMB_NONSYNONYMOUS
   if cancer=='Pancancer':X=design(a,'Main_logTMB');strata=a['Cancer.Type']
   else:X=pd.DataFrame({'variant':a.variant,'log2_TMB_plus1':np.log2(a.TMB+1)},index=a.index);strata=None
   if spec.startswith('MSI_'):X['MSI']=a.MSI_group.eq('MSI').astype(float)
   if spec=='MSI_complete_case_only':X=X.drop(columns='log2_TMB_plus1')
   X=X.loc[:,X.std()>0].astype(float);cx=Cox(a.SURVIVAL_MONTHS,a.SURVIVAL_EVENT,X,strata);f=cx.fit()
   row=dict(cancer=cancer,definition=definition,model=spec,n=len(a),events=int(a.SURVIVAL_EVENT.sum()),n_variant=int(a.variant.sum()),events_variant=int(a.loc[a.variant.eq(1),'SURVIVAL_EVENT'].sum()),HR=f['HR'][0],CI_low=f['lo'][0],CI_high=f['hi'][0],P=f['p'][0],converged=f['converged'],parameters=X.shape[1])
   if cancer=='CRC':row.update(cx.profile())
   rows.append(row);print(row,flush=True)
pd.DataFrame(rows).to_csv(R/'statistics/Samstein_MSI_TMB_sensitivity.csv',index=False)
