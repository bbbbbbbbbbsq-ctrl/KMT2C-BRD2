from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from survival_core import Cox, logrank

root = Path(__file__).resolve().parents[1]
out = root/'results'
def read(file):
    return pd.read_csv(root/'data'/file, float_precision='round_trip')

def model(d, time, event, terms, strata=None):
    fit = Cox(d[time], d[event], d[terms].to_numpy(float),strata).fit()
    assert fit['converged']
    return [fit[key][0] for key in ['HR','lo','hi','p']]

def cox_results(d, event, estimates):
    v = d.variant.eq(1)
    return [len(d),d[event].sum(),v.sum(),d.loc[v,event].sum(),*estimates]

cox_fields = ['Patients','Deaths','Variant n','Variant deaths','HR','Lower 95% CI','Upper 95% CI','Wald P']
def tcga():
    freq = read('F1/1A.csv')
    pct = 100*freq.Mutated_samples/freq.Total_samples
    freq['Mutation_frequency_pct'] = pct
    freq.to_csv(out/'F1_mutations.csv',index=False)
    x = read('F2/clinical.csv')
    values = []
    for cancer, trait, a, n, b, m in x.iloc[:,:6].itertuples(index=False,name=None):
        counts = [[a,n-a],[b,m-b]]
        odds,p = stats.fisher_exact(counts)
        ci = stats.contingency.odds_ratio(counts).confidence_interval()
        values.append([odds,*ci,p])
    vals = np.column_stack([values,stats.false_discovery_control(np.array(values)[:,-1])])
    x[['Odds ratio','Lower 95% CI','Upper 95% CI','Fisher P','BH q']] = vals
    x.to_csv(out/'F2_clinical.csv',index=False)
    def group(c,definition):
        d = read('F2/'+c+'.csv')
        assert definition in ('pLOF','all-MUT') and d.Group.isin(['pLOF','other-MUT','WT']).all()
        if definition=='pLOF':
            d = d[d.Group!='other-MUT'].copy()
        d['variant'] = (d.Group!='WT').astype(int)
        return d
    km = read('F2/logrank.csv')
    results = []
    for i,row in km.iterrows():
        c,y,g,s = row.iloc[:4]
        d = group(c,g).dropna(subset=[y,y+'_order'])
        if s!='All':
            d = d[d.MSI_H == int(s=='MSI-H')]
        v = d.variant==1
        p = logrank(d[y+'_order'],d[y],d.variant)
        vals = [v.sum(),d.loc[v,y].sum(),(~v).sum(),d.loc[~v,y].sum(),p]
        results.append(vals)
    km[['Variant n','Variant events','WT n','WT events','Log-rank P']] = results
    km.to_csv(out/'F2_logrank.csv',index=False)
    fits = read('F2/cox.csv')
    results = []
    for i,row in fits.iterrows():
        c,g,adjust = row.iloc[:3]
        terms = ['variant','MSI_H','stage_late','age_gt60']
        d = group(c,g).dropna(subset=terms+['OS_order','OS'])
        vals = model(d,'OS_order','OS',terms if adjust=='Adjusted' else terms[:1])
        results.append(cox_results(d,'OS',vals))
    fits[cox_fields] = results
    fits.to_csv(out/'F2_cox.csv',index=False)
    print('TCGA:',len(x),'clinical tests,',len(km),'log-rank comparisons and',len(fits),'Cox models.')

def immune():
    rows = []
    for cancer in ['CRC','UCEC']:
        d = read('F4/'+cancer+'_distributions.csv.gz')
        for msi,s in d.groupby('MSI'):
            for feature in d.columns[2:]:
                a = s.loc[s.Group=='pLOF',feature].dropna()
                b = s.loc[s.Group=='WT',feature].dropna()
                u,p = stats.mannwhitneyu(a,b,method='asymptotic',use_continuity=True)
                rows.append([cancer,msi,feature,len(b),len(a),b.median(),a.median(),2*u/(len(a)*len(b))-1,p])
    res = pd.DataFrame(rows,columns=['cancer','MSI','feature','WT_n','pLOF_n','WT_median','pLOF_median','rank_biserial','P'])
    groups = res.groupby(['cancer','MSI'])
    assert res.P.notna().all() and not res.empty
    res['q'] = groups.P.transform(lambda p: stats.false_discovery_control(p))
    res.to_csv(out/'F4_immune.csv',index=False)
    mapping = read('F4/panels.csv')
    panel = mapping[mapping.panel.isin(list('CDEFGHIJ'))]
    sub = panel.merge(res,left_on=['cancer','column'],right_on=['cancer','feature'],validate='one_to_many')
    assert set(sub.panel)==set(panel.panel)
    sub.to_csv(out/'F4_CJ.csv',index=False)
    print('Immune screen:',len(res),'comparisons. CRC minimum q =',res[res.cancer=='CRC'].q.min())

def ici():
    design = read('F4/cox.csv')
    k = read('F4/logrank.csv')
    models, counts = {}, {}
    for (cohort,pop,g),block in design.groupby(['Cohort','Population','Variant group']):
        d = read('F4/'+cohort+'.csv')
        if pop=='CRC':
            d = d[d.stratum=='CRC'].copy()
        assert g in ('pLOF','all-MUT') and d.Group.isin(['pLOF','other-MUT','WT']).all()
        if g=='pLOF':
            d = d[d.Group!='other-MUT'].copy()
        d['variant'] = (d.Group!='WT').astype(int)
        d['logTMB'] = np.log2(1+d.TMB)
        d['MSI'] = d.MSI_group.map({'MSI':1,'MSS':0})
        p = logrank(d.time_order,d.SURVIVAL_EVENT,d.variant)
        ix = (k.Cohort==cohort)&(k.Population==pop)&(k['Variant group']==g)
        assert ix.sum()==1
        v = d.variant.eq(1)
        counts[k.index[ix][0]] = [v.sum(),d.loc[v,'SURVIVAL_EVENT'].sum(),(~v).sum(),d.loc[~v,'SURVIVAL_EVENT'].sum(),p]
        extra = []
        if pop!='CRC':
            d['CTLA4'] = (d.Drug_class=='CTLA4').astype(float)
            d['Combo'] = (d.Drug_class=='Combo').astype(float)
            extra = ['female','CTLA4','Combo']
            if cohort=='Samstein':
                age = pd.get_dummies(d.age_bin,prefix='age',drop_first=True,dtype=float)
                d = d.join(age)
                extra += age.columns.tolist()
        for i,r in block.iterrows():
            terms = ['variant','TMB' if r.Adjustment=='Linear TMB' else 'logTMB']+extra
            if 'MSI' in r.Adjustment:
                terms.append('MSI')
            u = d.dropna(subset=terms)
            strata = None if pop=='CRC' else u.stratum
            vals = model(u,'time_order','SURVIVAL_EVENT',terms,strata)
            models[i] = cox_results(u,'SURVIVAL_EVENT',vals)
    k[['Variant n','Variant deaths','WT n','WT deaths','Log-rank P']] = [counts[i] for i in k.index]
    design[cox_fields] = [models[i] for i in design.index]
    k.to_csv(out/'F4_logrank.csv',index=False)
    design.to_csv(out/'F4_cox.csv',index=False)
    print('ICI:',len(k),'log-rank tests and',len(design),'adjusted Cox models.')

if __name__=='__main__':
    out.mkdir(exist_ok=True)
    tcga()
    ici()
    immune()
