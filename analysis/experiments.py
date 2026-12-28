from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

root = Path(__file__).resolve().parents[1]
out = root/'results'
def holm(p):
    o = np.argsort(p)
    ordered = np.asarray(p)[o]
    vals = np.maximum.accumulate(ordered*np.arange(len(p),0,-1))
    return np.minimum(1,vals[np.argsort(o)])

def factorial():
    d = pd.read_csv(root/'data/F9/9.csv')
    edu = root/'data/F9/EdU.csv'
    if edu.exists():
        add = pd.read_csv(edu)
        assert add.columns.equals(d.columns) and add.endpoint.eq('EdU_pct').all()
        d = pd.concat([d,add],ignore_index=True)
    assert d[['BRD2_OE_or_siKMT2C','siBRD2']].isin([0,1]).all().all()
    assert d.design.isin(['rescue','dual_knockdown']).all()
    factors = ['BRD2_OE_or_siKMT2C','siBRD2']
    if any(d[c].nunique()!=2 for c in factors):
        raise ValueError('Incomplete factorial design')
    d['group'] = 2*d[factors[0]]+d[factors[1]]
    contrasts = [(0,1),(2,3),(0,2),(1,3)]
    rows = []
    for key,block in d.groupby(['cell','design','endpoint']):
        assert not block.duplicated(['group','observation']).any()
        g = block.groupby('group').value
        if set(g.groups)!=set(range(4)) or g.size().min()<2 or not np.isfinite(block.value).all():
            raise ValueError(f'Incomplete factorial observations in {key}')
        df = len(block)-g.ngroups
        mse = ((block.value-g.transform('mean'))**2).sum()/df
        mu = g.mean().to_numpy()
        n = g.size().to_numpy()
        diff = (mu[3]-mu[2])-(mu[1]-mu[0])
        f = diff**2/(mse*np.sum(1/n))
        rows.append([*key,'interaction',diff,1,df,f,stats.f.sf(f,1,df),np.nan])
        tests = []
        for i,j in contrasts:
            diff = mu[j]-mu[i]
            t = diff/np.sqrt(mse*(1/n[i]+1/n[j]))
            tests.append([*key,f'{j+1} vs {i+1}',diff,1,df,t*t,2*stats.t.sf(abs(t),df)])
        for row,p in zip(tests,holm([r[-1] for r in tests])):
            rows.append(row+[p])
    a = pd.DataFrame(rows,columns='cell design endpoint test difference df1 df2 F P P_Holm'.split())
    a.to_csv(out/'F9_contrasts.csv',index=False)
    e = pd.read_csv(root/'data/F9/EdU_F.csv')
    assert np.isfinite(e[['F_stat','df1','df2']]).all().all() and e.F_stat.ge(0).all() and e[['df1','df2']].gt(0).all().all()
    e['P_from_F'] = stats.f.sf(e.F_stat,e.df1,e.df2)
    e.to_csv(out/'F9_EdU_summary_check.csv',index=False)
    print('Figure 9:',a.test.eq('interaction').sum(),'factorial fits and',len(e),'EdU F-to-P checks.')

def s7c(source=None):
    """Compare raw colony counts in each cell line using a two-sided Welch t test."""
    source = root / 'data/F7/S7C.csv' if source is None else source
    counts = pd.read_csv(source)
    required = ['cell', 'Group', 'observation', 'colonies']
    if not set(required).issubset(counts.columns) or counts[required].isna().any().any():
        raise ValueError('S7C requires complete cell, Group, observation and colonies fields.')
    if counts.empty or counts.duplicated(['cell', 'Group', 'observation']).any():
        raise ValueError('Expected one S7C count per biological replicate and group.')
    counts['colonies'] = pd.to_numeric(counts['colonies'], errors='raise')
    if not np.isfinite(counts.colonies).all() or (counts.colonies < 0).any() or (counts.colonies % 1 != 0).any():
        raise ValueError('S7C requires non-negative integer colony counts before normalization.')

    groups = ('si-NC', 'si-BRD2-1')
    rows = []
    for cell, block in counts.groupby('cell'):
        if set(block.Group) != set(groups):
            raise ValueError(f'{cell}: verify the S7C group labels. Expected si-NC and si-BRD2-1.')
        control, treated = [block.loc[block.Group == label, 'colonies'].to_numpy() for label in groups]
        if len(control) != 3 or len(treated) != 3:
            raise ValueError(f'{cell}: S7C requires three independent experiments per group.')
        if control.mean() == 0 or (np.ptp(control) == 0 and np.ptp(treated) == 0):
            raise ValueError(f'{cell}: cannot compute the relative mean or Welch statistic.')
        test = stats.ttest_ind(treated, control, equal_var=False, alternative='two-sided')
        rows.append([cell, control.mean(), treated.mean(), treated.mean() / control.mean(),
                     test.statistic, test.df, test.pvalue])

    columns = ['cell', *groups, 'relative_mean', 't', 'df', 'P']
    result = pd.DataFrame(rows, columns=columns)
    out.mkdir(exist_ok=True)
    result.to_csv(out / 'S7C.csv', index=False)
    return result


def supplement():
    s7c()
    flow = pd.read_csv(root/'data/F7/S8B.csv')
    r = []
    for base,treated in [('si-NC','si-BRD2'),('Vehicle','BBC0403')]:
        x,y = [flow.loc[flow.Group==g,'apoptosis_pct'] for g in (base,treated)]
        r.append([base,treated,x.mean(),y.mean(),*stats.f_oneway(x,y)])
    pd.DataFrame(r,columns=['control','treatment','control_mean','treated_mean','F','P']).to_csv(out/'S8B.csv',index=False)
    rows = []
    for panel in ['S7E','S7F']:
        q = pd.read_csv(root/f'data/F7/{panel}.csv')
        for cell,g in q.groupby('cell'):
            g = g.set_index('target').drop(columns='cell')
            delta = g.sub(g.loc['GAPDH'],axis=1).drop(index='GAPDH')
            diff = delta.filter(regex='^si').mean(axis=1)-delta.filter(regex='^NC').mean(axis=1)
            for gene,value in diff.items():
                rows.append([panel,cell,gene,value,2**(-value)])
    pd.DataFrame(rows,columns=['panel','cell','target','ddCt','fold_change']).to_csv(out/'S7_EF.csv',index=False)

if __name__=='__main__':
    out.mkdir(exist_ok=True)
    factorial()
    supplement()
