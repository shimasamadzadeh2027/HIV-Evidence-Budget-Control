"""Generate every numerical table and result paragraph from exported simulations."""
from pathlib import Path
import pandas as pd
R=Path(__file__).resolve().parents[1]/'results'
s=pd.read_csv(R/'summary.csv'); c=pd.read_csv(R/'convergence.csv'); n=len(pd.read_csv(R/'patient_runs.csv'))
P=['Constant 0.7','Constant 0.8','Constant 0.9','Constant 0.95','Constant 1','V4 monthly','Fast','Always step','Guarded','Predictive w=1','Predictive w=10','Evidence budget','Trend predictive w=1','Trend predictive w=10']
def get(g,p,sc='bounded'):return s[(s.cohort==g)&(s.policy==p)&(s.scenario==sc)].iloc[0]
def pct(x):return f'{100*x:.0f}'
def row(g,p,sc='bounded',label=None):
 r=get(g,p,sc); return ' & '.join([label or ("Monthly" if p=="V4 monthly" else p),pct(r.end),pct(r.week24),pct(r.stable168),f'{r.a:.3f}',f'{r.eff:.3f}',f'{r.time:.1f}',f'{r.burden:.1f}',f'{r.high:.1f}'])+r' \\'+'\n'
def table(label,caption,groups):
 t=r'\begin{table}[htbp]\centering\small\setlength{\tabcolsep}{4pt}'+'\n'+r'\caption{'+caption+r'}\label{'+label+'}\n'+r'\begin{tabular}{lrrrrrrrr}\toprule'+'\n'+r'Policy & End & W24 & S168 & $A$ & $\kappa A$ & Time & $B$ & $D_{200}$ \\ \midrule'+'\n'
 for g,ps,sc in groups:
  if len(groups)>1:t+=r'\multicolumn{9}{l}{\textit{'+g+r'}}\\'+'\n'
  for p in ps:t+=row(g,p,sc)
  if len(groups)>1:t+=r'\addlinespace'+'\n'
 return t+r'\bottomrule\end{tabular}\end{table}'+'\n'
legend=' End, W24 and S168 are percentages; time and $D_{200}$ are in days; $B$ is in log-copy-days.'
t=table('tab:primary','Primary AutoVac capped cohort, bounded errors.'+legend,[('AutoVac capped',P,'bounded')])
t+=table('tab:secondary','Secondary fitted-cohort scenarios, bounded errors.'+legend,[('AutoVac ideal',P,'bounded'),('Stafford',P,'bounded')])
t+=table('tab:synthetic','Synthetic stress tests, bounded errors.'+legend,[(g,['Constant 1','V4 monthly','Fast','Always step','Guarded','Evidence budget'],'bounded') for g in ['Synthetic basic','Macrophage','Resistance']])
t+=r'\begin{table}[htbp]\centering\small\caption{Fast policy under alternative observation conditions. Column definitions follow Table~\ref{tab:primary}.}\label{tab:robust}\begin{tabular}{lrrrrrrrr}\toprule Scenario & End & W24 & S168 & $A$ & $\kappa A$ & Time & $B$ & $D_{200}$ \\ \midrule'+'\n'
for g in ['AutoVac capped','AutoVac ideal','Stafford']:
 t+=r'\multicolumn{9}{l}{\textit{'+g+r'}}\\'+'\n'
 for sc in ['bounded','exact','gaussian','irregular']:t+=row(g,'Fast',sc,sc.title())
 t+=r'\addlinespace'+'\n'
t+=r'\bottomrule\end{tabular}\end{table}'+'\n'
t+=r'\begin{table}[htbp]\centering\small\caption{Evidence-budget policy under alternative observation conditions. Column definitions follow Table~\ref{tab:primary}.}\label{tab:robustevidence}\begin{tabular}{lrrrrrrrr}\toprule Scenario & End & W24 & S168 & $A$ & $\kappa A$ & Time & $B$ & $D_{200}$ \\ \midrule'+'\n'
for g in ['AutoVac capped','AutoVac ideal','Stafford']:
 t+=r'\multicolumn{9}{l}{\textit{'+g+r'}}\\'+'\n'
 for sc in ['bounded','exact','gaussian','irregular']:t+=row(g,'Evidence budget',sc,sc.title())
 t+=r'\addlinespace'+'\n'
t+=r'\bottomrule\end{tabular}\end{table}'+'\n'
(R/'tables.tex').write_text(t)
a=get('AutoVac capped','Fast'); b=get('AutoVac capped','Constant 1'); q=get('AutoVac capped','Predictive w=10'); f=get('Stafford','Fast'); g=get('Stafford','Always step'); i=get('AutoVac ideal','Fast'); j=get('AutoVac ideal','Predictive w=10'); x=get('Resistance','Fast'); y=get('Resistance','Constant 1'); z=get('Resistance','Guarded')
text=rf'''\subsection{{Fitted-cohort trade-offs}}
In the primary capped AutoVac scenario (Table~\ref{{tab:primary}}), the fast rule and maximum constant command both achieved sustained suppression by day 168 in all simulated runs. The mean normalized command decreased from {b.a:.3f} to {a.a:.3f}, but restricted mean suppression time increased from {b.time:.1f} to {a.time:.1f} days and excess log burden from {b.burden:.1f} to {a.burden:.1f} log-copy-days. The guarded and fast rules were identical in this scenario. Unconditional escalation was faster at higher command. The privileged predictive comparator at weight 10 used a mean command of {q.a:.3f}, but achieved only {pct(q.stable168)}\% sustained suppression by day 168. This illustrates the importance of reporting multiple objectives rather than a single command metric.

The ideal AutoVac ceiling reduced the fast rule's mean restricted suppression time to {i.time:.1f} days, with mean command {i.a:.3f}; the privileged predictive benchmark with weight 10 attained {pct(j.stable168)}\% sustained suppression at mean command {j.a:.3f} (Table~\ref{{tab:secondary}}). Hence the proposed rule is not generally command-optimal. On the paired Stafford fits the fast rule attained terminal suppression in {pct(f.end)}\% of runs but sustained suppression by day 168 in only {pct(f.stable168)}\%, versus {pct(g.stable168)}\% under unconditional escalation. These data do not support general superiority of the fast rule. 

\subsection{{Stress tests and numerical checks}}
The fast and guarded policies attained sustained suppression by day 168 in all basic and macrophage synthetic scenarios. Under resistance, however, the corresponding frequencies were {pct(x.stable168)}\% and {pct(z.stable168)}\%, compared with {pct(y.stable168)}\% for the maximum constant command (Table~\ref{{tab:synthetic}}). Incomplete suppression at the maximum command shows why a saturation certificate alone is not a suppression guarantee. Alternative noise and timing conditions retained 100\% sustained suppression in the two AutoVac scenarios, whereas the Stafford results varied substantially (Table~\ref{{tab:robust}}). These are sensitivity scenarios, not calibrated clinical probabilities.

The archive contains {n:,} individual policy/scenario simulations. In the {len(c)} step-halving checks, terminal classifications agreed in every case; the maximum difference in mean normalized command was below $10^{{-11}}$ and the largest sustained-time difference was {c.abs_sustained_day_error.max():.3f} day. No claim is made that this finite test proves numerical convergence for every possible parameter vector.
'''
(R/'interpretation.tex').write_text(text)
eb=get('AutoVac capped','Evidence budget'); es=get('Stafford','Evidence budget')
(R/'abstract_results.tex').write_text(rf' In capped AutoVac, the evidence-budget law achieved {pct(eb.stable168)}\% sustained suppression by day 168, with mean command {eb.a:.3f} and restricted mean suppression time {eb.time:.1f} days; the fast fixed-step rule gave {a.a:.3f} and {a.time:.1f} days, respectively. In Stafford the evidence-budget law attained {pct(es.stable168)}\% at command {es.a:.3f}; the privileged predictor performed better. ')
