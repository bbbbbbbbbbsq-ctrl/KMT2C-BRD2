from pathlib import Path
import sys,json,shutil
import numpy as np,pandas as pd
from scipy.stats import chi2
from survival_core import Cox,logrank,km
ROOT=Path(__file__).resolve().parents[1];WORK=ROOT.parent;SRC=ROOT/'sources';RAW=SRC/'Samstein_raw'
def save(d,name):d.to_csv(ROOT/'statistics'/name,index=False,encoding='utf-8-sig')
def annotate(m):
 m=m.copy();c=m.Consequence.fillna('');vc=m.Variant_Classification.fillna('')
 core=vc.isin(['Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins']) | ((vc=='Splice_Site')&c.str.contains('splice_donor_variant|splice_acceptor_variant'))
 broad=core|c.str.contains('start_lost|stop_lost')
 nonsyn=vc.isin(['Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins','Splice_Site','Translation_Start_Site','Nonstop_Mutation','Missense_Mutation','In_Frame_Del','In_Frame_Ins'])
 m['pLOF_strict']=core;m['pLOF']=broad;m['MUT']=nonsyn;return m

def classify(d,m,idcol='Sample.ID'):
 mm=annotate(m);lof=set(mm.loc[mm.pLOF,'Tumor_Sample_Barcode']);mut=set(mm.loc[mm.MUT,'Tumor_Sample_Barcode']);d=d.copy();d['Group']=np.where(d[idcol].isin(lof),'pLOF',np.where(d[idcol].isin(mut),'other-MUT','WT'));return d

def subset(d,definition,cancer='Pancancer'):
 a=d.copy()
 if cancer=='CRC':a=a[a['Cancer.Type']=='Colorectal Cancer'].copy()
 if definition=='pLOF':a=a[a.Group.isin(['pLOF','WT'])].copy();a['variant']=(a.Group=='pLOF').astype(int)
 else:a['variant']=(a.Group!='WT').astype(int)
 return a

def design(d,mode):
 X=pd.DataFrame({'variant':d.variant.astype(float)},index=d.index)
 if mode=='Original_R':
  X['TMB']=d.TMB;X['older_age']=d.Age_decade.isin(['61-70','>71']).astype(float);X['Female']=(d.GENDER=='F').astype(float)
  X['CTLA4']=(d.Drug_class=='CTLA4').astype(float);X['Combo']=(d.Drug_class=='Combo').astype(float)
  X=pd.concat([X,pd.get_dummies(d['Cancer.Type'],prefix='cancer',drop_first=True,dtype=float)],axis=1)
 elif mode.startswith('CRC_'):
  if mode!='CRC_unadjusted':X['log2_TMB_plus1']=np.log2(d.TMB+1)
 elif mode!='Unadjusted':
  X=pd.concat([X,pd.get_dummies(d.Age_decade,prefix='age',drop_first=True,dtype=float)],axis=1)
  X['Female']=(d.GENDER=='F').astype(float)
  X['CTLA4']=(d.Drug_class=='CTLA4').astype(float);X['Combo']=(d.Drug_class=='Combo').astype(float)
  if mode in ['Main_logTMB','Panel_adjusted']:X['log2_TMB_plus1']=np.log2(d.TMB+1)
  if mode=='Linear_TMB':X['TMB']=d.TMB
  if mode=='Panel_adjusted':X=pd.concat([X,pd.get_dummies(d['Gene.Panel'],prefix='assay',drop_first=True,dtype=float)],axis=1)
 X=X.loc[:,X.std()>0].astype(float)
 return X

modelrows=[];coefrows=[]
def run(d,definition,cancer,mode,label,profile=False):
 X=design(d,mode);strata=d['Cancer.Type'].to_numpy() if mode not in ['Unadjusted','Original_R','CRC_unadjusted','CRC_logTMB'] else None
 cx=Cox(d.SURVIVAL_MONTHS,d.SURVIVAL_EVENT,X.to_numpy(),strata=strata);fit=cx.fit()
 row=dict(cohort=label,cancer=cancer,definition=definition,model=mode,n=len(d),events=int(d.SURVIVAL_EVENT.sum()),n_WT=int((d.variant==0).sum()),n_variant=int(d.variant.sum()),events_variant=int(d.loc[d.variant==1,'SURVIVAL_EVENT'].sum()),HR=fit['HR'][0],CI_low=fit['lo'][0],CI_high=fit['hi'][0],P=fit['p'][0],converged=fit['converged'],gradient_max=fit['gradient_max'],parameters=len(X.columns),covariates=';'.join(X.columns),strata='cancer type' if strata is not None else '')
 if profile:row.update(cx.profile())
 if mode=='Main_logTMB':
  xd=np.column_stack([X.to_numpy(),np.zeros(len(X))]);dyn=Cox(d.SURVIVAL_MONTHS,d.SURVIVAL_EVENT,xd,strata=strata,dynamic_index=0);dfit=dyn.fit(start=np.r_[cx.beta,0]);row['genotype_time_interaction_P']=chi2.sf(max(0,2*(dfit['ll']-fit['ll'])),1)
 modelrows.append(row)
 for i,c in enumerate(X.columns):coefrows.append(dict(cohort=label,cancer=cancer,definition=definition,model=mode,term=c,beta=fit['beta'][i],SE=fit['se'][i],HR=fit['HR'][i],CI_low=fit['lo'][i],CI_high=fit['hi'][i],P=fit['p'][i]))
 print(label,cancer,definition,mode,'n',len(d),'HR',round(row['HR'],4),'P',round(row['P'],6),flush=True)
 return row

def main():
 original=pd.read_csv(SRC/'survival.csv');m=pd.read_csv(SRC/'MUT.csv');s=pd.read_csv(RAW/'data_clinical_sample.txt',sep='\t',comment='#');pt=pd.read_csv(RAW/'data_clinical_patient.txt',sep='\t',comment='#');panel=pd.read_csv(RAW/'data_gene_panel_matrix.txt',sep='\t')
 d=classify(original,m);d['PATIENT_ID']=d['Sample.ID'].str.extract(r'^(P-\d+)')
 save(annotate(m),'Samstein_KMT2C_variant_annotation.csv')
 d['verified_sequenced_sample']=d['Sample.ID'].isin(set(panel.SAMPLE_ID));primary=d[d.verified_sequenced_sample].copy()

 coverage=[]
 for p in sorted(primary['Gene.Panel'].unique()):
  text=(ROOT/'sources/public'/('panel'+p.replace('IMPACT','')+'.txt')).read_text();genes=text.split('gene_list:')[-1].split();known=('KMT2C' in genes or 'MLL3' in genes or '58508' in genes);coverage.append(dict(panel=p,KMT2C_listed=known));assert known,(p,'coverage not verified')
 save(pd.DataFrame(coverage),'assay_coverage.csv')
 merged=primary.merge(s[['SAMPLE_ID','PATIENT_ID','TMB_NONSYNONYMOUS']],left_on='Sample.ID',right_on='SAMPLE_ID',suffixes=('','_raw'),validate='one_to_one')
 assert (merged.PATIENT_ID==merged.PATIENT_ID_raw).all()
 audit={'processed_n':len(original),'verified_n':len(primary),'excluded_unverified_samples':d.loc[~d.verified_sequenced_sample,'Sample.ID'].tolist(),'duplicate_patients':int(primary.PATIENT_ID.duplicated().sum()),'TMB_max_abs_difference_processed_vs_raw':float(np.abs(merged.TMB-merged.TMB_NONSYNONYMOUS).max()),'zero_month_records_retained':int(primary.SURVIVAL_MONTHS.eq(0).sum()),'MSI_in_original_clinical':False}
 (ROOT/'statistics/Samstein_input_audit.json').write_text(json.dumps(audit,indent=2))
 primary.to_csv(ROOT/'data/Samstein.csv',index=False)
 save(primary.groupby(['Cancer.Type','Group']).agg(n=('Sample.ID','size'),events=('SURVIVAL_EVENT','sum'),median_TMB=('TMB','median')).reset_index(),'Samstein_groups_by_cancer.csv')
 kmrows=[]
 for definition in ['pLOF','MUT']:
  for cancer in ['Pancancer','CRC']:
   old=subset(d,definition,cancer);row=run(old,definition,cancer,'Unadjusted',f'Original_{len(original)}')
   a=subset(primary,definition,cancer)
   for group,x in a.groupby('variant'):
    arr=km(x.SURVIVAL_MONTHS,x.SURVIVAL_EVENT);med=arr[arr[:,1]<=.5,0];kmrows.append(dict(cancer=cancer,definition=definition,group=definition if group else 'WT',n=len(x),events=int(x.SURVIVAL_EVENT.sum()),median_OS=float(med[0]) if len(med) else np.nan,logrank_P=logrank(a.SURVIVAL_MONTHS,a.SURVIVAL_EVENT,a.variant)))
   modes=['Unadjusted','Clinical_cancer_stratified','Main_logTMB','Linear_TMB','Panel_adjusted'] if cancer=='Pancancer' else ['CRC_unadjusted','CRC_logTMB']
   for mode in modes:run(a,definition,cancer,mode,'Samstein_verified',profile=(cancer=='CRC'))
 run(subset(d,'pLOF'),'pLOF','Pancancer','Original_R',f'Original_{len(original)}')
 save(pd.DataFrame(kmrows),'Samstein_KM_summary.csv');save(pd.DataFrame(modelrows),'Samstein_model_results.csv');save(pd.DataFrame(coefrows),'Samstein_all_coefficients.csv')
if __name__=='__main__':main()
