from pathlib import Path
for _folder in ("statistics", "data", "figures", "panels"):
    (Path(__file__).resolve().parents[1] / _folder).mkdir(parents=True, exist_ok=True)

import json
import numpy as np
import pandas as pd
import base_screen
ROOT=Path(__file__).resolve().parents[1]
MAPPING = list(pd.read_csv(ROOT.parents[2]/'data/annotations/immune_scores.csv').itertuples(index=False,name=None))

def write(d,p):d.to_csv(p,index=False,encoding='utf-8-sig',na_rep='NA',float_format='%.17g')

def main():
 raw=pd.read_csv(ROOT/'sources/scores.tsv.gz',sep='\t')
 records=[];audit=[];variants=[]
 for c in ['CRC','UCEC']:
  d=pd.read_csv(ROOT/f'data/{c}_input.csv')
  oldcols=list(d.columns);n0=len(d)
  for source,name,col in MAPPING:
   row=raw[(raw.Source==source)&(raw.SetName==name)];assert len(row)==1
   v=row.iloc[0,2:]
   s=pd.DataFrame({'sample':v.index,'Value':pd.to_numeric(v,errors='coerce').values})
   s=s[s['sample'].str[13:15]=='01'].copy();s['ID']=s['sample'].str[:12]
   dup=s[s.ID.duplicated(False)].copy()
   dup['cancer']=c;dup['column']=col
   if len(dup):records.append(dup)

   s=s.sort_values('sample').drop_duplicates('ID').set_index('ID')
   vals=d.ID.map(s.Value)
   if col in d:
    both=d[col].notna()&vals.notna();assert np.allclose(d.loc[both,col],vals[both],rtol=1e-10,atol=1e-10)
    assert d[col].notna().sum()==vals.notna().sum()
   else:d[col]=vals
   audit.append(dict(cancer=c,column=col,nonmissing=int(d[col].notna().sum())))
  v=pd.read_csv(ROOT/f'data/{c}_variants.csv')
  cons=v.consequence.fillna('').str.split(',').apply(set)
  strict=v.classification.isin(['Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins'])|((v.classification=='Splice_Site')&cons.apply(lambda s:bool(s&{'splice_acceptor_variant','splice_donor_variant'})))
  expanded=strict|cons.apply(lambda s:bool(s&{'start_lost','stop_lost','stop_gained'}))|v.classification.isin(['Translation_Start_Site','Nonstop_Mutation'])
  quality=(v['filter']=='PASS') if c=='CRC' else pd.Series(True,index=v.index)
  strict_ids=set(v.loc[strict&quality,'ID']);expanded_ids=set(v.loc[expanded&quality,'ID'])
  assert strict_ids==set(d.loc[d.Group=='pLOF','ID'])
  d['Expanded']=d.Group
  d.loc[d.ID.isin(expanded_ids),'Expanded']='pLOF'
  v['strict_pLOF_qualifying']=strict&quality;v['literature_broad_qualifying']=expanded&quality;v['cancer']=c
  variants.append(v)
  assert strict_ids==expanded_ids,'A group change must be explicitly reviewed before analysis'
  assert len(d)==n0
  for ms in ['MSI-H','MSS/MSI-L']:
   x=d[d.MSI==ms]
   audit.append(dict(cancer=c,column='pLOF_definition',stratum=ms,strict_n=int((x.Group=='pLOF').sum()),broad_n=int((x.Expanded=='pLOF').sum())))
  write(d,ROOT/f'data/{c}.csv')
 write(pd.DataFrame(audit),ROOT/'statistics/coverage_and_definition_audit.csv')
 write(pd.concat(variants),ROOT/'statistics/variant_definition_evidence.csv')
 if records:write(pd.concat(records),ROOT/'statistics/source_duplicate_primary_samples.csv')
 base_screen.EXTRA=list(dict.fromkeys(base_screen.EXTRA+[m[2] for m in MAPPING]+['TMB_NONSYNONYMOUS','PanImmune__HRD','PanImmune__SNV_neoantigen_count']))
 base_screen.main()
 print('Core four endpoints were fixed before these new test results; strict and literature-broad pLOF assign identical patients.')

if __name__=='__main__':main()
