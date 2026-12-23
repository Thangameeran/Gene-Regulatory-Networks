from pathlib import Path
import numpy as np
import pandas as pd
out = Path(__file__).resolve().parent
rng = np.random.default_rng(37)
n = 24
a,b = rng.normal(size=(2,n))
noise = lambda: rng.normal(scale=.45,size=n)
x = pd.DataFrame({'TF_A':a,'TF_B':b,'GENE_1':a+noise(),'GENE_2':-a+noise(),'GENE_3':b+noise(),'GENE_4':b+noise(),'GENE_5':rng.normal(size=n),'GENE_6':rng.normal(size=n)}, index=[f'S{i+1:02}' for i in range(n)])
x.to_csv(out/'synthetic_expression.csv',index_label='sample_id')
pd.DataFrame([(tf,t) for tf in ['TF_A','TF_B'] for t in [f'GENE_{i}' for i in range(1,7)]], columns=['tf','target']).to_csv(out/'synthetic_pairs.csv',index=False)
