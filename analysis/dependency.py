from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

root = Path(__file__).resolve().parents[1]
settings = pd.read_csv(root/'settings.csv',index_col='key').value
out = root/'results'
def read(file, **kwargs):
    return pd.read_csv(root/'data/F6'/file, keep_default_na=False,na_values=['','NA'],
                       float_precision='round_trip', **kwargs)

def rank(s,method='min'):
    return s.rank(ascending=False,method=method).astype(int)

def combine(values):
    a = pd.concat(values,axis=1,join='inner')
    ranks = a.apply(rank)
    a['mean_rank'] = ranks.mean(axis=1)
    a['combined_rank'] = rank(-a.mean_rank)
    return a.join(ranks.add_suffix('_rank')).sort_values(['combined_rank','mean_rank'])

def screen():
    dependency,gretta,tab = {},{},[]
    for c in ['CRC','UCEC']:
        g = read(c+'_GRETTA.csv.gz').set_index('GeneNames').Interaction_score
        lo,hi = rank(g),rank(g,'max')
        assert g.index.is_unique and g.notna().all()
        if gretta and len(g)!=gene_count:
            raise ValueError('GRETTA gene counts differ by lineage')
        gene_count = len(g)
        gretta[c] = str(lo['BRD2'])+'–'+str(hi['BRD2'])
        pd.DataFrame(dict(score=g,rank_min=lo,rank_max=hi)).to_csv(out/f'F6_{c}_GRETTA.csv.gz')
        t = read(c+'_dependency.csv.gz').set_index('Gene')
        assert t.index.is_unique
        ok = t['p.raw'].notna()
        t = t[['diff','p.raw']].copy()
        t['FDR'] = np.nan
        t.loc[ok,'FDR'] = stats.false_discovery_control(t.loc[ok,'p.raw'])
        t[['p.raw','FDR']].to_csv(out/f'F6_{c}_BH.csv.gz')
        dependency[c] = t['diff']
    def record(values,name):
        a = combine(values)
        a.to_csv(out/f'F6_{name}.csv.gz')
        b = a.loc['BRD2']
        return [int(b.CRC_rank),int(b.UCEC_rank),int(b.combined_rank),len(a)]
    tab.append(record(dependency,'probability'))
    m = read('models.csv').set_index('ID')
    calls = read('variants.csv').groupby('ID').LikelyLoF.max()
    code = calls.map({True:'LikelyLoF',False:'Other variant'})
    assert m.Group.eq(code.reindex(m.index).fillna('No recorded variant')).all()
    y = read('effects.csv.gz',index_col=0).T
    assert m.index.is_unique and m.index.equals(y.index) and not y.empty
    effect = {'likely':{},'any':{}}
    betas = {}
    for c,d in m.groupby('Cancer'):
        z = y.loc[d.index]
        ref = d.Group.eq('No recorded variant')
        case = d.Group.eq('LikelyLoF')
        for label,index in [('likely',case),('any',~ref)]:
            effect[label][c] = z.loc[index].median()-z.loc[ref].median()
        use = (case|ref)&d.MSI.notna()
        print(c,'regression models, likely LoF / reference:',sum(case&use),sum(ref&use))
        for adj in [False,True]:
            x = np.column_stack([np.ones(sum(use)),case[use],d.MSI[use]])
            if not adj:
                x = x[:,:2]
            coef,_,k,_ = np.linalg.lstsq(x,z.loc[use].values,rcond=None)
            assert k==x.shape[1]
            key = c+('_MSI' if adj else '_unadjusted')
            betas[key] = pd.Series(coef[1],index=z.columns)
    for label,values in effect.items():
        tab.append(record(values,label))
    tab.append([gretta['CRC'],gretta['UCEC'],None,len(g)])
    reg = pd.DataFrame(betas)
    reg = reg.join(reg.apply(rank).add_suffix('_rank'))
    reg.to_csv(out/'F6_regression.csv.gz')
    for adj in ['unadjusted','MSI']:
        tab.append([reg.loc['BRD2',c+'_'+adj+'_rank'] for c in ['CRC','UCEC']]+[None,len(reg)])
    calc = pd.DataFrame(tab,columns=['CRC rank','UCEC rank','Combined rank','Genes ranked'],dtype=object).map(lambda v: 'NA' if v is None else str(v))
    calc.insert(0,'BRD2 analysis',['Dependency probability (LOF vs WT)', 'Gene effect (likely LoF)', 'Gene effect (any variant)', 'GRETTA interaction score', 'Likely LoF regression (unadjusted)', 'Likely LoF regression (MSI-adjusted)'])
    calc.to_csv(out/'S11.csv',index=False)
    print('Computed',len(calc),'BRD2 rank comparisons.')

def drugs():
    h = read('6H.csv')
    groups = read('CRC.csv').set_index('ID').Group
    assert groups.index.is_unique and h.ID.map(groups).eq(h.Group).all()
    assert h.include.eq(h.Group.isin(['LOF','WT'])).all()
    assert not h.duplicated(['ID','Drug']).any()
    assert h.Group.isin(['WT','LOF','MUT']).all()
    h = h[h.include].assign(Cancer='CRC')
    for panel,d,label in [('G',read('6G.csv'),'MUT'),('H',h,'LOF')]:
        ref = 'WT'
        assert d.Group.isin([label,ref]).all()
        rows = []
        for (c,drug),g in d.groupby(['Cancer','Drug']):
            x = g.loc[g.Group==label,'lnIC50']
            y = g.loc[g.Group==ref,'lnIC50']
            if min(len(x),len(y))<settings.drug_min_group:
                continue
            method = 'exact' if max(len(x),len(y))<settings.exact_limit and g.lnIC50.is_unique else 'asymptotic'
            u,p = stats.mannwhitneyu(x,y,method=method)
            rows.append([c,drug,len(x),len(y),x.median(),y.median(),2*u/(len(x)*len(y))-1,p])
        table = pd.DataFrame(rows,columns='cancer drug n_case n_reference median_case median_reference delta P'.split())
        if panel=='H':
            table['q'] = stats.false_discovery_control(table.P)
        table.insert(2,'case',label)
        table.insert(3,'reference',ref)
        table.to_csv(out/f'F6{panel}.csv',index=False)
if __name__=='__main__':
    out.mkdir(exist_ok=True)
    screen()
    drugs()
