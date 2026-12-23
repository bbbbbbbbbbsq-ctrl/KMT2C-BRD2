from pathlib import Path
import json
import pandas as pd,numpy as np
from survival_core import Cox,logrank
from analyze_samstein import classify,annotate,subset
R=Path(__file__).resolve().parents[1];P=R/'sources/public'
pt=pd.read_csv(P/'chord_patient.tsv',sep='\t',comment='#');s=pd.read_csv(P/'chord_sample.tsv',sep='\t',comment='#');rx=pd.read_csv(P/'chord_treatment.tsv',sep='\t');seq=pd.read_csv(P/'chord_specimen.tsv',sep='\t');pan=pd.read_csv(P/'chord_gene_panel_matrix.tsv',sep='\t');m=pd.read_csv(P/'chord_KMT2C_variants.tsv',sep='\t')
agents=pd.read_csv(R.parents[2]/'data/annotations/ICI_agents.csv')
ici=set(agents.agent)
ctla=set(agents.loc[agents.CTLA4,'agent'])
z=rx[rx.AGENT.isin(ici)&rx.START_DATE.notna()].copy();first=z.groupby('PATIENT_ID').START_DATE.min().rename('ICI_start_day');at=z.merge(first,on='PATIENT_ID');at=at[at.START_DATE.eq(at.ICI_start_day)]
ag=at.groupby('PATIENT_ID').AGENT.agg(lambda x:';'.join(sorted(set(x))))
entry=pt.merge(first,on='PATIENT_ID',how='left').merge(ag.rename('first_ICI_agents'),on='PATIENT_ID',how='left');entry['n_cancer_types']=entry.PATIENT_ID.map(s.groupby('PATIENT_ID').CANCER_TYPE.nunique());entry['Cancer.Type']=entry.PATIENT_ID.map(s.groupby('PATIENT_ID').CANCER_TYPE.first())
entry['SURVIVAL_MONTHS']=pd.to_numeric(entry.OS_MONTHS,errors='coerce')-entry.ICI_start_day/(365/12)
entry['SURVIVAL_EVENT']=entry.OS_STATUS.map({'0:LIVING':0,'1:DECEASED':1})
entry['status']='eligible';entry.loc[entry.ICI_start_day.isna(),'status']='no_recorded_ICI';entry.loc[entry.status.eq('eligible')&entry.ICI_start_day.lt(0),'status']='ICI_precedes_first_sequencing';entry.loc[entry.status.eq('eligible')&entry.n_cancer_types.ne(1),'status']='multiple_cancer_types'
orig=pd.read_csv(R/'sources/survival.csv');old=set(orig['Sample.ID'].str.extract(r'^(P-\d+)')[0]);entry.loc[entry.status.eq('eligible')&entry.PATIENT_ID.isin(old),'status']='Samstein_overlap'
entry.loc[entry.status.eq('eligible')&(~entry.SURVIVAL_MONTHS.gt(0)|entry.SURVIVAL_EVENT.isna()),'status']='invalid_post_ICI_followup'
ss=s.merge(seq[['SAMPLE_ID','START_DATE']],on='SAMPLE_ID',validate='one_to_one').merge(first,on='PATIENT_ID');ss=ss[ss.START_DATE.le(ss.ICI_start_day)].sort_values(['PATIENT_ID','START_DATE','SAMPLE_ID']).drop_duplicates('PATIENT_ID',keep='last')
cols=['PATIENT_ID','SAMPLE_ID','START_DATE','GENE_PANEL','MSI_TYPE','MSI_SCORE','TMB_NONSYNONYMOUS','SAMPLE_TYPE','TUMOR_PURITY']
entry=entry.merge(ss[cols],on='PATIENT_ID',how='left',validate='one_to_one');entry.loc[entry.status.eq('eligible')&entry.SAMPLE_ID.isna(),'status']='no_pre_ICI_sample'
coverage={}
panel_ids=pd.read_csv(R.parents[2]/'data/annotations/CHORD_panels.csv',dtype=str).panel
for num in panel_ids:
 genes=(P/f'panel{num}.txt').read_text().split('gene_list:')[-1].split();coverage[f'IMPACT{num}']=('KMT2C' in genes or 'MLL3' in genes or '58508' in genes)
entry=entry.merge(pan[['SAMPLE_ID','mutations']],on='SAMPLE_ID',how='left',validate='many_to_one');entry['KMT2C_assayed']=entry.mutations.map(coverage).eq(True)
entry.loc[entry.status.eq('eligible')&~entry.KMT2C_assayed,'status']='KMT2C_assay_unverified'
entry.loc[entry.status.eq('eligible')&entry.TMB_NONSYNONYMOUS.isna(),'status']='TMB_missing'
entry['Drug_class']=entry.first_ICI_agents.fillna('').apply(lambda x: 'Combo' if (set(x.split(';'))&ctla) and (set(x.split(';'))-ctla-{''}) else 'CTLA4' if set(x.split(';'))&ctla else 'PD1PDL1')
entry['MSI_known']=entry.MSI_TYPE.isin(['Stable','Instable']);entry['MSI_group']=np.where(entry.MSI_known,np.where(entry.MSI_TYPE.eq('Instable'),'MSI','MSS'),'Unknown')
entry['TMB']=entry.TMB_NONSYNONYMOUS
entry=classify(entry,m,idcol='SAMPLE_ID');entry.loc[~entry.KMT2C_assayed,'Group']='Unknown_assay'
entry.to_csv(R/'data/CHORD_all_patient_eligibility.csv',index=False)
a=entry[entry.status.eq('eligible')].copy();assert not a.PATIENT_ID.isin(old).any();assert a.PATIENT_ID.is_unique
a.to_csv(R/'data/CHORD.csv',index=False)
entry.groupby(['Cancer.Type','status'],dropna=False).size().rename('n').reset_index().to_csv(R/'statistics/CHORD_cohort_flow.csv',index=False)
a.groupby(['Cancer.Type','Group','MSI_group']).agg(n=('PATIENT_ID','size'),events=('SURVIVAL_EVENT','sum')).reset_index().to_csv(R/'statistics/CHORD_groups.csv',index=False)
annotate(m).to_csv(R/'statistics/CHORD_KMT2C_variant_annotation.csv',index=False)
print('Eligible',len(a),'CRC',a['Cancer.Type'].eq('Colorectal Cancer').sum(),flush=True)
print(a.groupby(['Cancer.Type','Group']).agg(n=('PATIENT_ID','size'),events=('SURVIVAL_EVENT','sum')).to_string(),flush=True)
rows=[]
for definition in ['pLOF','MUT']:
 for cancer in ['CRC','Pancancer']:
  dd=subset(a,definition,cancer)
  for mode in ['Unadjusted','logTMB','MSI_complete_case_logTMB']:
   d=dd.copy()
   if mode.startswith('MSI'):d=d[d.MSI_known].copy()
   if mode!='Unadjusted' and cancer=='Pancancer':d=d[d.GENDER.isin(['Female','Male'])].copy()
   X=pd.DataFrame({'variant':d.variant.astype(float)},index=d.index);strata=None
   if mode!='Unadjusted':
    X['log2_TMB_plus1']=np.log2(d.TMB+1)
    if cancer=='Pancancer':
     X['Female']=d.GENDER.eq('Female').astype(float);X['CTLA4']=d.Drug_class.eq('CTLA4').astype(float);X['Combo']=d.Drug_class.eq('Combo').astype(float);strata=d['Cancer.Type']
    if mode.startswith('MSI'):X['MSI']=d.MSI_group.eq('MSI').astype(float)
   X=X.loc[:,X.std()>0].astype(float)
   row=dict(cohort='CHORD_nonoverlap',cancer=cancer,definition=definition,model=mode,n=len(d),events=int(d.SURVIVAL_EVENT.sum()),n_WT=int(d.variant.eq(0).sum()),n_variant=int(d.variant.sum()),events_variant=int(d.loc[d.variant.eq(1),'SURVIVAL_EVENT'].sum()),covariates=';'.join(X.columns),strata='cancer type' if strata is not None else '',logrank_P=logrank(d.SURVIVAL_MONTHS,d.SURVIVAL_EVENT,d.variant))
   if row['events_variant']>=1 and d.variant.nunique()==2:
    cx=Cox(d.SURVIVAL_MONTHS,d.SURVIVAL_EVENT,X,strata);f=cx.fit();row.update(HR=f['HR'][0],CI_low=f['lo'][0],CI_high=f['hi'][0],P=f['p'][0],converged=f['converged'],gradient_max=f['gradient_max'])
    if cancer=='CRC':row.update(cx.profile())
   else:row['fit_note']='Not fitted: absent group or no variant-group death events'
   rows.append(row);print(row,flush=True)
pd.DataFrame(rows).to_csv(R/'statistics/CHORD_model_results.csv',index=False)
