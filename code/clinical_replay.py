"""Retrospective observational audit, NOT an intervention or causal evaluation."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from run import evidence_update
ROOT=Path(__file__).resolve().parents[1]
L=100.; rho=.5
rows=[]
for line in (ROOT/'data/actg315_transcription.txt').read_text().splitlines():
    if not line or line.startswith('#'): continue
    pid,*pairs=line.split()
    for pair in pairs:
        day,log=pair.split(':'); rows.append((len(rows)+1,int(pid),int(day),float(log)))
df=pd.DataFrame(rows,columns=['source_row','patient','day','log10_RNA'])
assert len(df)==361 and df.patient.nunique()==46 and not df.duplicated(['patient','day']).any()
df['censored']=np.isclose(df.log10_RNA,1.6990,atol=1e-8,rtol=0)
assert (df.loc[~df.censored,'log10_RNA']>=2).all()
df.to_csv(ROOT/'data/actg315_viral_load.csv',index=False)
metrics=[]; events=[]; observed=[]
for pid,d in df.groupby('patient'):
    d=d.sort_values('day'); seen=d.censored.cummax(); redetect=(~d.censored)&seen
    observed.append(dict(patient=pid,n_visits=len(d),last_day=d.day.iloc[-1],ever_nondetect=bool(d.censored.any()),last_nondetect=bool(d.censored.iloc[-1]),redetection=bool(redetect.any()),first_nondetect_day=d.loc[d.censored,'day'].min()))
    for spacing in [0,14,28]:
        pick=[]
        for row in d.itertuples():
            if not pick or row.day-pick[-1].day>=spacing:pick.append(row)
        for rule in ["Fast","Guarded","Evidence budget"]:
            guarded=rule=="Guarded"; evidence=rule=="Evidence budget"; debt=0.
            a=.6;prev=None;flags=0;changes=0;cap_day=np.nan; n_detect=0
            for row in pick:
                detect=not row.censored and row.log10_RNA>np.log10(L)
                b=L if row.censored else max(L,10**row.log10_RNA)
                flag=bool(prev is not None and detect and (b>rho*prev or (guarded and row.day>=84)))
                old=a
                if evidence:
                    flag=False
                    if prev is not None and detect and a<1-1e-10:
                        a,debt,_=evidence_update(a,debt,b,prev,L)
                        flag=a>old+1e-10
                        if flag: flags+=1
                elif flag:
                    flags+=1;a=1. if guarded and row.day>=84 else min(1.,a+.2)
                if a>old+1e-10:changes+=1
                if a>=1-1e-10 and np.isnan(cap_day):cap_day=row.day
                n_detect+=int(detect); prev=b
                events.append(dict(patient=pid,spacing=spacing,rule=rule,guarded=guarded,day=row.day,log10_RNA=row.log10_RNA,censored=row.censored,flag=flag,command=a))
            metrics.append(dict(patient=pid,spacing=spacing,rule=rule,guarded=guarded,selected_visits=len(pick),detectable=n_detect,flags=flags,changes=changes,cap_day=cap_day,cap=not np.isnan(cap_day),final_command=a,last_selected_day=pick[-1].day))
m=pd.DataFrame(metrics);o=pd.DataFrame(observed);e=pd.DataFrame(events)
m.to_csv(ROOT/'results/actg315_replay_patient.csv',index=False);o.to_csv(ROOT/'results/actg315_observed_patient.csv',index=False);e.to_csv(ROOT/'results/actg315_replay_events.csv',index=False)
a=m.groupby(['spacing','rule'],sort=False).agg(visits=('selected_visits','sum'),flags=('flags','sum'),changes=('changes','sum'),cap=('cap','sum'),median_cap_day=('cap_day','median'),final=('final_command','mean')).reset_index();a.to_csv(ROOT/'results/actg315_replay_summary.csv',index=False)
print(o[['ever_nondetect','last_nondetect','redetection']].sum());print('first nondetect median:',o.first_nondetect_day.median());print('follow-up median:',o.last_day.median());print(a.to_string(index=False))
fig,ax=plt.subplots(1,2,figsize=(9,3.8),constrained_layout=True)
for _,d in df.groupby('patient'):
    d=d.sort_values('day'); yy=np.where(d.censored,2,d.log10_RNA);ax[0].plot(d.day,yy,color='#32658d',alpha=.25,lw=.8);ax[0].scatter(d.loc[d.censored,'day'],np.full(d.censored.sum(),2),marker='v',s=9,color='#a34732',alpha=.5)
ax[0].axhline(2,color='0.4',ls='--',lw=.8);ax[0].set(xlabel='Days after ART initiation',ylabel='Observed log10 RNA (copies/mL)',title='ACTG 315: observed trajectories')
for sp in [0,14,28]:
    sub=e[(e.spacing==sp)&(e.rule=="Fast")];days=np.arange(197);v=[]
    for day in days:
        active=o[o.last_day>=day].patient;vv=sub[(sub.day<=day)&sub.patient.isin(active)].groupby('patient').tail(1).command;v.append(vv.mean() if len(vv) else np.nan)
    ax[1].plot(days,v,label='All visits' if sp==0 else f'>= {sp} days')
ax[1].set(xlabel='Days after ART initiation',ylabel='Mean hypothetical command',ylim=(.58,1.02),title='Retrospective decision replay');ax[1].legend(fontsize=8);fig.savefig(ROOT/'figures/clinical_replay.pdf');plt.close(fig)
# The figure only averages participants with a visit by that day and follow-up through it.
t=r'\begin{table}[htbp]\centering\small\caption{Retrospective ACTG 315 replay: 46 observed records, no feedback intervention. Increases are strict command changes under all three policies. Cap-day median is conditional on reaching the hypothetical cap.}\label{tab:replay}\begin{tabular}{llrrrrr}\toprule Visit selection & Rule & Visits & Increases & Cap ($n$) & Cap day & Final $a$ \\ \midrule'+'\n'
for r in a.itertuples():
    label='All' if r.spacing==0 else rf'$\geq {r.spacing}$ d'
    t+=f'{label} & {r.rule} & {r.visits} & {r.changes} & {r.cap} & {r.median_cap_day:.1f} & {r.final:.3f}'+r' \\'+'\n'
t+=r'\bottomrule\end{tabular}\end{table}'+'\n'
(ROOT/'results/clinical_table.tex').write_text(t)
u=a[(a.spacing==0)&(a.rule=="Fast")].iloc[0];v=a[(a.spacing==14)&(a.rule=="Fast")].iloc[0];w=a[(a.spacing==28)&(a.rule=="Fast")].iloc[0]
eb=a[a.rule=='Evidence budget'].set_index('spacing')
(ROOT/'results/clinical_results.tex').write_text(rf'''Of the 46 patients, {int(o.ever_nondetect.sum())} had at least one reported nondetect, {int(o.redetection.sum())} had a later detectable measurement after a nondetect, and {int(o.last_nondetect.sum())} had a nondetect at their last available visit. Median observed follow-up was {o.last_day.median():.0f} days; median first recorded nondetect among those with a nondetect was {o.first_nondetect_day.median():.0f} days. These are descriptive observed-data counts, not fixed-horizon treatment probabilities. Using all visits, the fast rule would have reached the hypothetical cap in {int(u.cap)}/46 records, compared with {int(v.cap)}/46 and {int(w.cap)}/46 after greedy 14- and 28-day thinning (Table~\ref{{tab:replay}}). The evidence-budget rule would attain the cap in {int(eb.loc[0,"cap"])}/46, {int(eb.loc[14,"cap"])}/46 and {int(eb.loc[28,"cap"])}/46 records, respectively. This illustrates dependence on observation frequency. Longer observation intervals can postpone escalation or miss a recurrence, while closely spaced visits can produce flags even during a generally declining course. No observed patient received the hypothetical commands; neither the observed RNA curves nor the replayed commands estimate the causal effect of the policy. Figure~\ref{{fig:clinical}} displays the original measured trajectories and replay commands separately.''')
