from pathlib import Path
import pandas as pd
r=Path(__file__).resolve().parents[1];rows=[]
for name,file in [('Samstein','MSI.csv'),('CHORD','CHORD.csv')]:
 d=pd.read_csv(r/'data'/file)
 for cancer in ['CRC','All_available_cancers']:
  dd=d[d['Cancer.Type'].eq('Colorectal Cancer')] if cancer=='CRC' else d
  for group,g in dd.groupby('Group'):
   q=g.TMB.quantile([.25,.5,.75]);rows.append(dict(cohort=name,population=cancer,group=group,n=len(g),deaths=int(g.SURVIVAL_EVENT.sum()),TMB_Q1=q.iloc[0],TMB_median=q.iloc[1],TMB_Q3=q.iloc[2],MSI=int(g.MSI_group.eq('MSI').sum()),MSS=int(g.MSI_group.eq('MSS').sum()),MSI_unknown=int(g.MSI_group.eq('Unknown').sum()),Female=int(g.GENDER.isin(['F','Female']).sum()),Sex_unknown=int((~g.GENDER.isin(['M','F','Female','Male'])).sum()),PD1_PDL1=int(g.Drug_class.eq('PD1PDL1').sum()),CTLA4=int(g.Drug_class.eq('CTLA4').sum()),Combo=int(g.Drug_class.eq('Combo').sum())))
pd.DataFrame(rows).to_csv(r/'statistics/baseline_group_summary.csv',index=False)
