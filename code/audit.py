"""V6 independent diagnostic tables from regenerated per-run outputs."""
from pathlib import Path
import math
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]/'results'
d=pd.read_csv(R/'patient_runs.csv'); s=pd.read_csv(R/'summary.csv'); p=pd.read_csv(R/'model_parameters.csv'); c=pd.read_csv(R/'convergence.csv')
assert not d.duplicated(['cohort','patient','policy','seed','scenario']).any()
assert d.min_state.min()>-1e-7
assert len(p)==330 and len(d)==5580, (len(p),len(d))
assert len(c)==120
ed=d[d.policy=='Evidence budget'];assert ed.pre_cap_detect.max()<=8 and ed.pre_cap_evidence.max()<=16+1e-10
assert ed[ed.final_action<1-1e-10].pre_cap_detect.max()<=7
print('evidence budget runs:',len(ed),'maximum pre-cap detectable visits:',ed.pre_cap_detect.max(),'maximum evidence:',ed.pre_cap_evidence.max())
# Globally valid bound on production with a>=0.6 (Fast); no assumed equilibrium convergence.
# T+I bound, then each I <= total bound. Resistance uses Iw+Ir total bound.
L=50.; eta=.2; C=L*10**eta; tau=14.
bs=[]
for z in p.itertuples():
    n=max(z.T0+z.I0+(z.M0 if z.model==3 else 0),(z.s+z.r)/min(z.d,z.delta))
    if z.model==0: P=z.p*(1-z.cap*.6)*n
    elif z.model==1: P=z.p*n
    elif z.model==2:
        nm=max(z.M0+z.J0,z.sm/min(z.dm,z.di)); P=(1-z.cap*.6)*(z.p*n+z.km*nm)
    else: P=z.p*max(1-z.cap*.6,z.q*(1-z.alpha*z.cap*.6))*n
    Q=P/z.c; vmax=max(z.V0+(z.J0 if z.model==3 else 0),Q)
    # Vdot=P(t)-cV, 0<=P(t)<=P; |Vdot|<=c*vmax.
    legacy=C+tau*z.c*vmax/2
    envelope=C if Q<=C else Q/(1+(Q/C-1)*math.exp(-z.c*tau))
    # The envelope uses both nondetect endpoints, not global initial condition.
    bs.append([z.cohort,z.patient,P,vmax,z.c*vmax,legacy,envelope])
b=pd.DataFrame(bs,columns=['cohort','patient','Pmax','Vmax','M','lipschitz_bound','envelope_bound']);b.to_csv(R/'intersample_bounds.csv',index=False)
cohorts=['AutoVac capped','AutoVac ideal','Stafford','Synthetic basic','Macrophage','Resistance']
def sci(x):
    a,b=f'{x:.3e}'.split('e');return rf'${a}\times10^{{{int(b)}}}$'
t=r'''\begin{table}[htbp]\centering\small
\caption{Conditional asymptotic intersample bounds (copies/mL), medians across parameter vectors, for the fast policy with $a\geq0.6$ and regular 14-day visits. The bounds apply only on the non-cap branch.}\label{tab:bounds}
\begin{tabular}{lrrr}\toprule Cohort & Lipschitz & Source envelope & Sample bound \\ \midrule
'''
for g in cohorts:
    x=b[b.cohort==g];t+=f'{g} & {sci(x.lipschitz_bound.median())} & {sci(x.envelope_bound.median())} & {C:.1f}'+r' \\'+'\n'
t+=r'\bottomrule\end{tabular}\end{table}'+'\n'
# paired noise diagnostic: means across patients of exact and averaged bounded runs.
noise=[]
for g in cohorts[:3]:
    x=d[(d.cohort==g)&(d.policy=='Fast')].copy();x['s168']=x.sustained_day.le(168);x['cap']=x.final_action.ge(1-1e-10)
    v=x[x.scenario=='bounded'].groupby('patient')[['s168','mean_action','changes','cap','noise_induced','noise_missed']].mean()
    u=x[x.scenario=='exact'].set_index('patient')[['s168','mean_action','changes','cap','noise_induced','noise_missed']].astype(float)
    assert set(v.index)==set(u.index)
    for pid in v.index:
        noise.append([g,pid,*u.loc[pid],*v.loc[pid],*(v.loc[pid]-u.loc[pid])])
cols=['s168','mean_action','changes','cap','noise_induced','noise_missed']
n=pd.DataFrame(noise,columns=['cohort','patient']+[prefix+k for prefix in ['exact_','bounded_','diff_'] for k in cols]);n.to_csv(R/'noise_paired.csv',index=False)
t+=r'''\begin{table}[htbp]\centering\small\setlength{\tabcolsep}{4pt}
\caption{Paired fast-rule noise audit. S168 and cap are percentages; $A$ is mean command. Induced and missed are mean counts of decision discrepancies on the noisy trajectory before cap.}\label{tab:noiseaudit}
\begin{tabular}{llrrrrr}\toprule Cohort & Assay & S168 & $A$ & Cap & Induced & Missed \\ \midrule
'''
for g in cohorts[:3]:
    x=n[n.cohort==g].mean(numeric_only=True)
    for k in ['exact_','bounded_']:
        t+=f'{g if k=="exact_" else ""} & {k[:-1].title()} & {100*x[k+"s168"]:.0f} & {x[k+"mean_action"]:.3f} & {100*x[k+"cap"]:.0f} & {x[k+"noise_induced"]:.2f} & {x[k+"noise_missed"]:.2f}'+r' \\'+'\n'
    t+=r'\addlinespace'+'\n'
t+=r'\bottomrule\end{tabular}\end{table}'+'\n'
(R/'audit_tables.tex').write_text(t)
def get(g,k,sc='bounded'):return s[(s.cohort==g)&(s.policy==k)&(s.scenario==sc)].iloc[0]
f=get('Stafford','Fast');o=get('Stafford','Predictive w=10');v=get('Stafford','Trend predictive w=10');e=get('Stafford','Evidence budget');u=get('AutoVac capped','Evidence budget');a=get('AutoVac capped','Fast');nn=n[n.cohort=='Stafford'].mean(numeric_only=True);bb=b[b.cohort=='Stafford'].median(numeric_only=True)
# Quantify robust equilibrium threshold, distinct from suppression at finite L.
sp=p[p.cohort=='Stafford'];r0=sp.beta*sp.p*sp.s/(sp.d*sp.delta*sp.c);med=np.median(1-1/r0)
text=rf'''\subsection{{Information-matched comparison and evidence budget}}
In the Stafford scenario, the privileged weight-10 predictor used a lower mean command than Fast ({o.a:.3f} versus {f.a:.3f}), with S168 of {100*o.stable168:.0f}\% versus {100*f.stable168:.0f}\%, restricted time {o.time:.1f} versus {f.time:.1f} days, and burden {o.burden:.1f} versus {f.burden:.1f}. The comparator's true-state and parameter access is substantial; the result nevertheless establishes that Fast is not generally Pareto superior on the reported metrics. The information-matched trend predictor (weight 10) used {v.a:.3f} with S168 {100*v.stable168:.0f}\%, and restricted time {v.time:.1f} days. This is a deliberately simple empirical predictor, not an optimal output-feedback MPC. The evidence-budget rule achieved S168 {100*e.stable168:.0f}\% with mean command {e.a:.3f} in Stafford, and {100*u.stable168:.0f}\% with mean command {u.a:.3f} in capped AutoVac (Fast: {a.a:.3f}). In the capped AutoVac simulation it shortened the restricted suppression time from {a.time:.1f} to {u.time:.1f} days; in Stafford, from {f.time:.1f} to {e.time:.1f} days. Across all {len(ed)} evidence-budget runs the largest pre-cap detection count was {ed.pre_cap_detect.max():.0f}, consistent with the theoretical bound of eight. The alternative observation conditions are reported in Table~\ref{{tab:robustevidence}}. In the synthetic basic and macrophage cohorts the evidence budget approached the unconditional-escalation command and reduced time at elevated load, rather than preserving the low mean command of Fast. The policy is not tuned on the test fits; its advantage is the explicit finite detection budget rather than universal numerical dominance. The Stafford median infection-free critical abstract efficacy $1-1/\R(0)$ is {med:.3f}, calculated from paired parameters; this is not the efficacy needed to cross a positive assay threshold in finite time.

\subsection{{Noise-triggered escalation and intersample bounds}}
The paired Stafford audit (Table~\ref{{tab:noiseaudit}}) gives exact and bounded-error S168 of {100*nn.exact_s168:.0f}\% and {100*nn.bounded_s168:.0f}\%, respectively; mean commands are {nn.exact_mean_action:.3f} and {nn.bounded_mean_action:.3f}. The bounded-error runs have {nn.bounded_noise_induced:.2f} induced and {nn.bounded_noise_missed:.2f} missed flags per run on average. These comparisons use each realized noisy trajectory and its own true state at the same visits for the flag diagnostic; the paired exact runs are separate closed-loop trajectories. The mean number of strict increases was {nn.bounded_changes:.1f} in both settings and the cap frequency was {100*nn.bounded_cap:.0f}\% in both. The differing timing and path of increases, rather than a larger average count, can explain the improvement in sustained suppression. Noise can provoke early escalation, at a possible cost in command. It is not a recommendation to add assay noise. These ten fits and five fixed seeds per fit cannot support population-level inference or identify a causal clinical noise effect.

Table~\ref{{tab:bounds}} quantifies Corollary~\ref{{cor:continuous}} with $M=cV_{{\max}}$, which is valid because the source is nonnegative and at most $cV_{{\max}}$. The median Stafford Lipschitz bound is {sci(bb.lipschitz_bound)} copies/mL, compared with {sci(bb.envelope_bound)} for the two-sided source envelope. Both are far above the sampled bound of {C:.1f}; neither is a useful clinical intervisit guarantee at this cadence. For the convergent constant-input basic, macrophage and reservoir models the asymptotic non-cap bound is instead {C:.1f} by Proposition~\ref{{prop:lyap}}. This does not certify finite-horizon peak load or apply to every resistant model. The reported numerical bounds are conservative model-based certificates, not empirical maxima.'''
(R/'audit_results.tex').write_text(text)
print('audit: runs',len(d),'step checks',len(c),'same terminal',int(c.same_terminal_class.sum()),'min state',d.min_state.min())
print('Stafford',nn.to_dict());print(b.groupby('cohort')[['lipschitz_bound','envelope_bound']].median())
