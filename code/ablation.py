"""One-factor ablation of evidence accumulation and severity-dependent increments.
Regular 14-day visits and the same five bounded-error seeds as the primary study.
Uses the shared plant integrator, but a separately parameterized supervisor.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from numba import njit
from run import step,load,L,H,SEEDS
R=Path(__file__).resolve().parents[1]/'results'
@njit(cache=True)
def ablate(x,p,m,noise,Q,dmin,dmax,h=.05):
    n=int(round(H/h)); a=.6; E=0.; prev=L; area=0.; burden=0.; lastbad=0; changes=0; forced=0
    interval=int(round(14/h)); k=0
    for j in range(n):
        if j%interval==0:
            y=load(x,m)*10**noise[k]; b=max(L,y)
            if k>0 and y>L and a<1-1e-10:
                sev=min(1.,np.log10(b/L)); E+=1.+sev
                decline=b>.5*prev
                if decline or E>=Q:
                    if not decline: forced+=1
                    a=min(1.,a+dmin+(dmax-dmin)*sev); E=0.;changes+=1
            prev=b;k+=1
        v0=load(x,m); x=step(x,p,a,m,h); v=load(x,m)
        area+=a*h;burden+=(max(0.,np.log10(max(v0,1e-20)/L))+max(0.,np.log10(max(v,1e-20)/L)))*h/2
        if v>L:lastbad=j+1
    stable=(lastbad+1)*h if lastbad<n and load(x,m)<=L else H
    return area/H,stable,burden,changes,forced,a,int(stable<=168)
p=pd.read_csv(R/'model_parameters.csv'); old=pd.read_csv(R/'patient_runs.csv')
variants=[('Immediate, severity',1.,.1,.2),('Proposed',2.,.1,.2),('Larger budget',4.,.1,.2),('No budget',np.inf,.1,.2),('Fixed increment',2.,.2,.2)]
rows=[]
for z in p[p.cohort.isin(['AutoVac capped','Stafford'])].itertuples():
    param=np.array([z.s,z.d,z.beta,z.delta,z.p,z.c,z.r,z.cap,z.sm,z.dm,z.bm,z.di,z.km,z.alpha,z.q,z.mu]); initial=np.array([z.T0,z.I0,z.V0,z.M0,z.J0])
    for seed in SEEDS:
        noise=np.random.default_rng(seed).uniform(-.2,.2,200)
        for name,Q,dmin,dmax in variants:
            a,t,b,c,f,af,s=ablate(initial.copy(),param,z.model,noise,Q,dmin,dmax)
            if name=='Proposed':
                q=old[(old.cohort==z.cohort)&(old.patient==z.patient)&(old.policy=='Evidence budget')&(old.scenario=='bounded')&(old.seed==seed)].iloc[0]
                assert np.allclose([a,t,b,c,f,af,s],[q.mean_action,q.sustained_day if np.isfinite(q.sustained_day) else H,q.log_burden,q.changes,q.budget_forced,q.final_action,int(q.sustained_day<=168)],rtol=1e-9,atol=1e-8)
            rows.append([z.cohort,z.patient,seed,name,Q,dmin,dmax,a,t,b,c,f,af,s])
d=pd.DataFrame(rows,columns=['cohort','patient','seed','variant','Q','dmin','dmax','mean_command','restricted_time','burden','changes','budget_only_increases','final_command','s168']);d.to_csv(R/'ablation_runs.csv',index=False)
a=d.groupby(['cohort','variant']).agg(A=('mean_command','mean'),time=('restricted_time','mean'),B=('burden','mean'),S168=('s168','mean'),forced=('budget_only_increases','mean')).reset_index();a.to_csv(R/'ablation_summary.csv',index=False)
t=r'''\begin{table}[htbp]\centering\small\setlength{\tabcolsep}{4pt}
\caption{Evidence-rule ablation on the two primary fitted cohorts, five common bounded-error seeds per patient. S168 is a percentage; time is in days. $F$ counts increases that the decline trigger alone would not have requested. The proposed row repeats the original experiment.}\label{tab:ablation}
\begin{tabular}{lrrrrr}\toprule Variant & S168 & $A$ & Time & $B$ & $F$ \\ \midrule
'''
for g in ['AutoVac capped','Stafford']:
    t+=r'\multicolumn{6}{l}{\textit{'+g+r'}}\\'+'\n'
    for name,*_ in variants:
        r=a[(a.cohort==g)&(a.variant==name)].iloc[0];t+=f'{name} & {100*r.S168:.0f} & {r.A:.3f} & {r.time:.1f} & {r.B:.1f} & {r.forced:.2f}'+r' \\'+'\n'
    t+=r'\addlinespace'+'\n'
t+=r'\bottomrule\end{tabular}\end{table}'+'\n';(R/'ablation_table.tex').write_text(t)
print('Ablation records:',len(d),'default-matched:',len(d[d.variant=='Proposed']));print(a.to_string(index=False))
q=lambda g,v:a[(a.cohort==g)&(a.variant==v)].iloc[0]
a0=q('AutoVac capped','Proposed');a1=q('AutoVac capped','No budget');a2=q('AutoVac capped','Fixed increment');s0=q('Stafford','Proposed');s1=q('Stafford','No budget');s2=q('Stafford','Fixed increment');s3=q('Stafford','Immediate, severity');s4=q('Stafford','Larger budget')
(R/'ablation_results.tex').write_text(rf'''\subsection{{Ablation and independent numerical verification}}
The ablation (Table~\ref{{tab:ablation}}) separates the influence of the evidence trigger from the severity-dependent increment. In capped AutoVac, disabling the evidence trigger increased restricted mean suppression time from {a0.time:.1f} to {a1.time:.1f} days; replacing severity-dependent increments by fixed 0.2 gave {a2.time:.1f} days and a mean command of {a2.A:.3f}. In Stafford, disabling the trigger increased time from {s0.time:.1f} to {s1.time:.1f} days and reduced S168 from {100*s0.S168:.0f}\% to {100*s1.S168:.0f}\%. The fixed-step budget gave {s2.time:.1f} days and {100*s2.S168:.0f}\% at command {s2.A:.3f}. Hence the benefit of the severity-dependent increment itself is small in these scenarios. Immediate severity-based escalation attained {100*s3.S168:.0f}\% with restricted time {s3.time:.1f} days and command {s3.A:.3f}, whereas the larger budget attained {100*s4.S168:.0f}\% at {s4.A:.3f}. The chosen budget is not universally preferable: it controls decision frequency at the cost of delayed response relative to immediate escalation. The 100 proposed-policy ablation runs reproduced the original metrics; the remaining 400 runs are additional sensitivity scenarios, not additional patients.''')
