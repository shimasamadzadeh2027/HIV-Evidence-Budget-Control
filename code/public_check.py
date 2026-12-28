"""Re-execute V8 simulation code for the redistributable parameter cohorts only."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from run import COL, POL, initial, run_one, run_group
ROOT=Path(__file__).resolve().parents[1]
REF=ROOT/'reference_results'
PARAM=['s','d','beta','delta','p','c','r','cap','sm','dm','bm','di','km','alpha','q','mu']
KEY=['cohort','patient','policy','seed','scenario']

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--all',action='store_true',help='Run all redistributable simulation cases; may take time.');a=parser.parse_args()
    p=pd.read_csv(REF/'model_parameters.csv'); old=pd.read_csv(REF/'patient_runs.csv'); groups=[]; rows=[]
    for g,d in p.groupby('cohort',sort=False):
        vectors=[(str(int(z.patient)),np.array([getattr(z,k) for k in PARAM]),int(z.model)) for z in d.itertuples()]
        if a.all: groups.append((g,vectors))
        else:
            pid,param,m=vectors[0]
            for pol in [POL[6],POL[11]]:
                r,_=run_one(initial(param,m),param,m,pol,5,.05)
                rows.append([g,pid,pol[0],5,'bounded',*r])
    if a.all:
        with ProcessPoolExecutor(max_workers=5) as pool:
            for rr,_,_,_ in pool.map(run_group,groups):rows.extend(rr)
    d=pd.DataFrame(rows,columns=KEY+COL);d.patient=d.patient.astype(int)
    j=d.merge(old,on=KEY,how='left',validate='one_to_one',suffixes=('_new','_v8'),indicator=True)
    assert (j['_merge']=='both').all() and (not a.all or len(d)==len(old))
    for col in COL:
        np.testing.assert_allclose(j[col+'_new'],j[col+'_v8'],rtol=1e-8,atol=1e-7,equal_nan=True,err_msg=col)
    out=ROOT/'results';out.mkdir(exist_ok=True);d.to_csv(out/('public_runs.csv' if a.all else 'public_smoke.csv'),index=False)
    print(f'{len(d)} public simulation runs matched all {len(COL)} V8 numerical metrics within tolerance.')
if __name__=='__main__':main()
