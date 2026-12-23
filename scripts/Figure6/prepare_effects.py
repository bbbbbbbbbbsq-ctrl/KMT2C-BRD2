from pathlib import Path
import pandas as pd
import numpy as np

root = Path(__file__).resolve().parents[2]
data = root/'data/F6'
m = pd.read_csv(data/'models.csv').set_index('ID')
raw = pd.read_csv(data/"raw.csv",index_col=0)

y = -raw.dropna(axis=1).loc[m.index]
y.columns = y.columns.str.replace(r'\s*\(.*','',regex=True)
assert y.columns.is_unique and not y.empty
for cancer,d in m.groupby('Cancer'):
    ref = d.index[d.Group=='No recorded variant']
    y.loc[d.index] = y.loc[d.index].subtract(y.loc[ref].median(),axis=1)
ref = pd.read_csv(data/'effects.csv.gz',index_col=0,keep_default_na=False).T
np.testing.assert_allclose(y.loc[ref.index,ref.columns],ref,atol=1e-12)
print('Centered effects verified.')
