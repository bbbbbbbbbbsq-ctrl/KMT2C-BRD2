from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

root = Path(__file__).resolve().parents[1]
settings = pd.read_csv(root/'settings.csv',index_col='key').value
out = root/'results'
def read(name):
    return pd.read_csv(root/'data/F5'/name, float_precision='round_trip')

def test(d, outcome):
    a = d.Group.eq('LOF-like dominant').to_numpy()
    y = d[outcome].values
    m = d.MMR.eq('MMRd').to_numpy()
    u,p = stats.mannwhitneyu(y[a],y[~a],method='asymptotic')
    delta = 2*u/(a.sum()*(~a).sum())-1

    X = np.column_stack([np.ones(len(y)),a,m-m.mean()])
    inv = np.linalg.inv(X.T@X)
    beta = inv@X.T@y
    leverage = ((X@inv)*X).sum(axis=1)
    adj = X*((y-X@beta)/(1-leverage))[:,None]
    baseline,effect = np.eye(X.shape[1])[:2]
    L = np.vstack((baseline,baseline+effect,effect))
    se = np.sqrt(np.diag(L@inv@adj.T@adj@inv@L.T))
    est = L@beta
    err = stats.t.ppf((1+settings.confidence)/2,len(y)-X.shape[1])*se
    return [len(y[~a]),len(y[a]),np.median(y[~a]),np.median(y[a]),delta,p,
            *np.column_stack([est,est-err,est+err]).ravel(),
            2*stats.t.sf(abs(beta[1]/se[2]),len(y)-X.shape[1])]

def main():
    out.mkdir(exist_ok=True)
    assert set(read('reference.csv').ID)==set(pd.read_csv(root/'data/F3/CRC.csv').ID)
    epi = read('cells.csv')
    assert epi.groupby('ID').MMR.nunique().max()==1
    e = epi.groupby('ID')[['LOF_like','WT_like']].sum()
    e['selected'] = e.sum(axis=1)
    e = e[e.selected>=settings.min_epithelial].copy()
    e['fraction'] = e.LOF_like/e.selected
    cutoff = e.fraction.median()
    e['Group'] = np.where(e.fraction>=cutoff,'LOF-like dominant','WT-like dominant')
    e.sort_values('fraction').to_csv(out/'S5B.csv')
    scores = ['Coinhibitory','IFN_response','Activation','Exhaustion']
    props = ['Q1','Q4','Q2','Q3','HighCyto']
    rows = []
    for panel in ['H','K','K45']:
        h = panel=='H'
        target = read('pooled.csv' if panel=='K45' else '5'+panel+'.csv')
        fields = scores if h else props
        v = target
        assert v.ID.map(e.Group).eq(v.Group).all()
        assert v.MMR.eq(v.ID.map(epi.groupby('ID').MMR.first())).all()
        assert v.Cells.ge(settings.min_subset if h else settings.min_cd8).all()
        if not h:
            np.testing.assert_allclose(v[props[:-1]].sum(axis=1),100)
            np.testing.assert_allclose(v.HighCyto,v.Q1+v.Q4)
        for sub,d in v.groupby('Subset'):
            assert d.ID.is_unique
            for y in fields:
                rows.append([panel,sub,y,*test(d,y)])
    t = pd.DataFrame(rows,columns=('Panel Subset Outcome N_WTlike N_LOFlike Median_WTlike Median_LOFlike Delta P WTlike WTlike_LCL WTlike_UCL LOFlike LOFlike_LCL LOFlike_UCL Beta_MMR CI_low CI_high P_MMR').split())
    for key in ['','_MMR']:
        t['q'+key] = t.groupby('Panel')['P'+key].transform(lambda p: stats.false_discovery_control(p))
    t.to_csv(out/'F5_CD8.csv',index=False)
    print('CD8:',len(e),'patients at the epithelial split,',len(t),'tests across panels.')
if __name__=='__main__':
    main()
