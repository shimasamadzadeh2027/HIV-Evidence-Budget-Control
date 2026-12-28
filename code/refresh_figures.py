"""Regenerate the main-study figures from archived summaries and selected trajectories."""
import numpy as np
import pandas as pd
from run import ROOT, POL, cohorts, initial, run_one, plot
r=pd.read_csv(ROOT/'results/patient_runs.csv'); tr={}
for g in ['AutoVac capped','Stafford']:
    for pid,p,m in cohorts()[g]:
        for pol in POL:
            if pol[0] not in ('Constant 1','Fast','Always step','Evidence budget'):continue
            v,t=run_one(initial(p,m),p,m,pol,5,.05)
            q=r[(r.cohort==g)&(r.patient==int(pid))&(r.policy==pol[0])&(r.scenario=='bounded')&(r.seed==5)].iloc[0]
            assert np.allclose(v[:13],q.iloc[5:18].to_numpy(dtype=float),rtol=1e-10,atol=1e-9,equal_nan=True)
            tr[(g,pid,pol[0])]=t
plot(pd.read_csv(ROOT/'results/summary.csv'),tr)
print(f'Regenerated figures from {len(tr)} verified trajectories.')
