from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT=Path(__file__).resolve().parents[1]
PREFIXES=('quanTIseq__','EPIC__','MCPcounter__','TCIA__','ImmuCellAI__','xCell__','ESTIMATE__','TCGA_CD__','GSCA_ImmuCellAI__')
EXTRA=['legacy__M1/M2 macrophage score','legacy__CD274','legacy__CTLA4','legacy__cyt_score','PanImmune__IFN_gamma_Response','ImmuCellAI_ICB__Prediction_Score']

def bh(p):
 p=np.asarray(p,float);q=np.full(len(p),np.nan);valid=np.flatnonzero(np.isfinite(p))
 if len(valid):
  ix=valid[np.argsort(p[valid])];q[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*len(ix)/np.arange(1,len(ix)+1))[::-1])[::-1])
 return q

def write(d,name):d.to_csv(ROOT/'statistics'/name,index=False,encoding='utf-8-sig',na_rep='NA',float_format='%.15g')

def main():
 results=[];registry=[]
 for c in ['UCEC','CRC']:
  d=pd.read_csv(ROOT/f'data/{c}.csv')
  cols=[col for col in d if col.startswith(PREFIXES) or col in EXTRA]
  for col in cols:registry.append(dict(cancer=c,column=col,method=col.split('__')[0]))
  for ms in ['MSI-H','MSS/MSI-L']:
   sub=d[(d.MSI==ms)&d.Group.isin(['pLOF','WT'])]
   total_wt=(sub.Group=='WT').sum();total_lof=(sub.Group=='pLOF').sum()
   for col in cols:
    a=pd.to_numeric(sub.loc[sub.Group=='WT',col],errors='coerce').replace([np.inf,-np.inf],np.nan).dropna().to_numpy()
    b=pd.to_numeric(sub.loc[sub.Group=='pLOF',col],errors='coerce').replace([np.inf,-np.inf],np.nan).dropna().to_numpy()
    p=effect=np.nan;status='insufficient_n'
    if min(len(a),len(b))>=2:
     u,p=mannwhitneyu(b,a,alternative='two-sided',method='asymptotic',use_continuity=True)
     effect=2*u/(len(a)*len(b))-1;status='tested'
    results.append(dict(cancer=c,Stratum=ms,column=col,method=col.split('__')[0],n_WT=len(a),n_pLOF=len(b),
     total_WT=total_wt,total_pLOF=total_lof,coverage_WT=len(a)/total_wt,coverage_pLOF=len(b)/total_lof,
     median_WT=np.median(a) if len(a) else np.nan,median_pLOF=np.median(b) if len(b) else np.nan,
     rank_biserial=effect,p=p,test_status=status,
     adequate_coverage=(len(a)>=20 and len(b)>=5 and len(a)/total_wt>=.75 and len(b)/total_lof>=.75)))
 s=pd.DataFrame(results)
 s['q_all_candidates_in_stratum']=s.groupby(['cancer','Stratum'])['p'].transform(bh)
 s['q_all_candidates_in_cancer']=s.groupby('cancer')['p'].transform(bh)
 s['q_entire_screen']=bh(s.p)
 write(s,'all_candidate_results.csv');write(pd.DataFrame(registry),'candidate_registry.csv')
 for (c,ms),d in s.groupby(['cancer','Stratum']):
  out=d.sort_values(['q_entire_screen','p'])
  write(out,f'{c}_{ms.replace("/","_")}_ranked.csv')
  print('\n',c,ms,'candidates',len(d),'tested',d.p.notna().sum(),'nominal',sum(d.p<.05),'q_stratum',sum(d.q_all_candidates_in_stratum<.05),'q_entire',sum(d.q_entire_screen<.05))
  print(out[out.adequate_coverage][['column','n_WT','n_pLOF','rank_biserial','p','q_all_candidates_in_stratum','q_entire_screen']].head(18).to_string(index=False))

if __name__=='__main__':main()
