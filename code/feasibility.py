"""Equilibrium feasibility and patient-level sensitivity, no new fitted data."""
from pathlib import Path
import math
import numpy as np
import pandas as pd
from scipy.optimize import brentq
R=Path(__file__).resolve().parents[1]/'results'
p=pd.read_csv(R/'model_parameters.csv'); d=pd.read_csv(R/'patient_runs.csv')
L=50.; C=L*10**.2

def v_eq(z,a):
    if z.model==0:
        return max(0.,z.d*((1-z.cap*a)*z.beta*z.p*z.s/(z.d*z.delta*z.c)-1)/z.beta)
    b=z.beta*(1-z.cap*a)
    if b==0: return z.p*z.r/(z.delta*z.c)
    f=lambda v: b*z.s*v/(z.d+b*v)+z.r-z.delta*z.c*v/z.p
    return brentq(f,0.,z.p*(z.s+z.r)/(z.delta*z.c)+1.)

def a_min(z,v):
    if z.model==0:
        R0=z.beta*z.p*z.s/(z.d*z.delta*z.c)
        return max(0.,(1-(1+z.beta*v/z.d)/R0)/z.cap)
    D=z.delta*z.c*v/z.p-z.r
    if D<0: return np.inf
    if D>=z.s: return 0.
    return max(0.,(1-z.d*D/(z.beta*v*(z.s-D)))/z.cap)

rows=[]
for z in p[p.cohort.isin(['AutoVac capped','AutoVac ideal','Stafford'])].itertuples():
    al,ac=a_min(z,L),a_min(z,C); v1=v_eq(z,1.)
    for threshold,amin in [(L,al),(C,ac)]:
        assert (amin<=1+1e-10)==(v1<=threshold+1e-7)
        if 0<amin<=1: assert abs(v_eq(z,amin)-threshold)<1e-6
        if amin==0: assert v_eq(z,0)<=threshold+1e-7
    rows.append([z.cohort,z.patient,v1,al,ac,al<=1,ac<=1])
f=pd.DataFrame(rows,columns=['cohort','patient','Veq_at_cap','min_a_L','min_a_C','feasible_L','feasible_C']); f.to_csv(R/'equilibrium_feasibility.csv',index=False)
# Within each patient, average the common five seeds; compare only matched cohorts/seeds.
x=d[(d.scenario=='bounded')&d.cohort.isin(f.cohort.unique())&d.policy.isin(['Fast','Evidence budget'])].copy()
x['s168']=x.sustained_day.le(168); x['restricted']=x.sustained_day.fillna(365).clip(upper=365)
x=x.merge(f,on=['cohort','patient'],validate='many_to_one');x['below_equilibrium_L']=x.final_action+1e-10<x.min_a_L
x['below_equilibrium_C']=x.final_action+1e-10<x.min_a_C
s=x.groupby(['cohort','patient','policy']).agg(s168=('s168','mean'),command=('mean_action','mean'),time=('restricted','mean'),burden=('log_burden','mean'),final_command=('final_action','mean'),below_L=('below_equilibrium_L','mean'),below_C=('below_equilibrium_C','mean')).reset_index()
s.to_csv(R/'patient_level_sensitivity.csv',index=False)
# Check the analytic threshold against direct equilibrium calculations for all evaluated terminal commands.
for row in x.itertuples():
    z=p[(p.cohort==row.cohort)&(p.patient==row.patient)].iloc[0]
    v=v_eq(z,row.final_action)
    assert (v>L+1e-7)==row.below_equilibrium_L
    assert (v>C+1e-7)==row.below_equilibrium_C

t=r'''\begin{table}[htbp]\centering\small
\caption{Equilibrium feasibility of the fitted models. Thresholds use the true target $L=50$ and the bounded-error certificate $C=10^{0.2}L$. All summaries are descriptive; the two AutoVac scenarios reuse the same patients.}\label{tab:feasibility}
\begin{tabular}{lrrrrr}\toprule
Cohort & Feasible $L$ & Median $a_L$ & Median $a_C$ & Median $V^*(1)$ & \\
& ($n/10$) & & & (copies/mL) & \\ \midrule
'''
# Remove unnecessary empty column (table width and clarity).
t=t.replace('{lrrrrr}','{lrrrr}').replace(' & \\\\',' \\\\')
for g in ['AutoVac capped','AutoVac ideal','Stafford']:
    q=f[f.cohort==g]; t+=f'{g} & {int(q.feasible_L.sum())}/10 & {q.min_a_L.median():.3f} & {q.min_a_C.median():.3f} & {q.Veq_at_cap.median():.2f}'+r' \\'+'\n'
t+=r'\bottomrule\end{tabular}\end{table}'+'\n'
(R/'feasibility_table.tex').write_text(t)
q=s.pivot(index=['cohort','patient'],columns='policy',values=['s168','command','time','burden','below_L','below_C'])
q.to_csv(R/'patient_level_pairs.csv')
parts=[]
for g in ['AutoVac capped','Stafford']:
    z=q.loc[g]; dt=z['time']['Evidence budget']-z['time']['Fast']; da=z['command']['Evidence budget']-z['command']['Fast']; ds=z['s168']['Evidence budget']-z['s168']['Fast']
    e=x[(x.cohort==g)&(x.policy=='Evidence budget')]; ff=x[(x.cohort==g)&(x.policy=='Fast')]
    parts.append(rf'In {g}, Evidence budget shortened patient-averaged restricted suppression time in {sum(dt<-1e-8)}/10 fits (median paired change {dt.median():.1f} days; range {dt.min():.1f} to {dt.max():.1f}), with a median paired command change of {da.median():.3f}. S168 improved in {sum(ds>1e-8)}/10 fits and worsened in {sum(ds<-1e-8)}/10. At the final command, the model equilibrium exceeds $L$ in {int(ff.below_equilibrium_L.sum())}/{len(ff)} Fast and {int(e.below_equilibrium_L.sum())}/{len(e)} Evidence-budget runs. These are finite-horizon terminal-command diagnostics, not the eventual command or a population estimate.')
(R/'feasibility_results.tex').write_text(r'''\subsection{Equilibrium feasibility and patient-level sensitivity}
Table~\ref{tab:feasibility} reports the minimum equilibrium-suppressive commands from Proposition~\ref{prop:threshold}. They are model-based oracle quantities, never supplied to the output-feedback policies. Feasibility at the cap does not imply rapid suppression. Furthermore, the assay certificate targets $C$, not $L$; a command in the interval $[a_C,a_L)$ may be compatible with bounded-error nondetection despite an equilibrium above $L$. '''+'\n\n'.join(parts)+r''' Full paired patient summaries are supplied in the archive; no confidence interval treating the repeated seeds as independent patients is reported.''')
print(f.groupby('cohort')[['Veq_at_cap','min_a_L','min_a_C','feasible_L','feasible_C']].median().to_string()); print('\n'.join(parts))
