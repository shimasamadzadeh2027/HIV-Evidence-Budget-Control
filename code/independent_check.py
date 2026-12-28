"""Independent ODE integration and escalation implementation for selected runs.
Uses exported initial conditions and parameters, not run.py RHS or policy code.
Checks both exact and bounded observations on a common 0.05-day reporting grid.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
R=Path(__file__).resolve().parents[1]/'results'
p=pd.read_csv(R/'model_parameters.csv'); runs=pd.read_csv(R/'patient_runs.csv')
H=365.; h=.05; L=50.

def solve(z,policy,scenario,seed=5):
    m=z.model; x=np.array([z.T0,z.I0,z.V0,z.M0,z.J0]); u=lambda v: v[2]+(v[4] if m==3 else 0)
    a=1. if policy=='Constant 1' else .6; e=0.; prev=None
    noise=np.random.default_rng(seed).uniform(-.2,.2,200)
    if scenario=='exact':noise*=0
    trace=[u(x)]; area=0.; changes=0
    for k,t in enumerate(range(0,365,14)):
        y=u(x)*10**noise[k]; b=max(L,y)
        if policy!='Constant 1' and k>0 and y>L and a<1-1e-10:
            old=a
            if policy=='Fast':
                if b>.5*prev: a=min(1.,a+.2)
            else:
                sev=min(1.,np.log10(b/L)); e+=1+sev
                if b>.5*prev or e>=2: a=min(1.,a+.1+.1*sev);e=0.
            changes+=int(a>old+1e-10)
        prev=b; v=z.cap*a
        def rhs(_,x):
            T,I,V,M,J=x; f=z.beta*T*V
            if m==3:
                fr=z.beta*T*J
                return [z.s-z.d*T-f-fr,(1-z.mu)*f-z.delta*I,(1-v)*z.p*I-z.c*V,fr+z.mu*f-z.delta*M,(1-z.alpha*v)*z.q*z.p*M-z.c*J]
            if m==2:
                fm=z.bm*M*V
                return [z.s-z.d*T-f,f-z.delta*I,(1-v)*(z.p*I+z.km*J)-z.c*V,z.sm-z.dm*M-fm,fm-z.di*J]
            if m==1:f*=1-v
            return [z.s-z.d*T-f,f-z.delta*I+z.r,(1-v if m==0 else 1.)*z.p*I-z.c*V,0.,0.]
        stop=min(H,t+14); n=round((stop-t)/h); times=np.linspace(t,stop,n+1)[1:]
        sol=solve_ivp(rhs,(t,stop),x,method='DOP853',rtol=1e-10,atol=1e-11,t_eval=times)
        assert sol.success
        trace.extend(sol.y[2]+(sol.y[4] if m==3 else 0)); x=sol.y[:,-1]; area+=a*(stop-t)
    v=np.asarray(trace); assert len(v)==7301
    bad=np.flatnonzero(v>L); stable=(bad[-1]+1)*h if v[-1]<=L and len(bad) else (0. if not len(bad) else np.nan)
    burden=np.trapezoid(np.maximum(0,np.log10(np.maximum(v,1e-20)/L)),dx=h)
    return dict(end_supp=int(v[-1]<=L),week24_supp=int(v[3360]<=L),mean_action=area/H,sustained_day=stable,log_burden=burden,end_V=v[-1],changes=changes,final_action=a)

rows=[]
for g,sub in p.groupby('cohort',sort=False):
    for z in sub.iloc[[0,len(sub)-1]].itertuples():
        for pol in ['Constant 1','Fast','Evidence budget']:
            for sc in (['bounded','exact'] if len(sub)==10 and pol!='Constant 1' else ['bounded']):
                q=runs[(runs.cohort==g)&(runs.patient==z.patient)&(runs.policy==pol)&(runs.scenario==sc)&(runs.seed==5)].iloc[0]
                a=solve(z,pol,sc); out={'cohort':g,'patient':z.patient,'policy':pol,'scenario':sc}
                for key,val in a.items():out['abs_'+key+'_error']=abs(val-q[key]) if np.isfinite(val) else (0. if np.isnan(q[key]) else np.inf)
                rows.append(out)
                assert out['abs_end_supp_error']==0 and out['abs_week24_supp_error']==0
                assert out['abs_mean_action_error']<1e-9 and out['abs_final_action_error']<1e-9
                assert out['abs_sustained_day_error']<=h+1e-8
                assert out['abs_changes_error']==0
                assert out['abs_log_burden_error']<.02
    print('independent solver:',g,flush=True)
a=pd.DataFrame(rows);a.to_csv(R/'independent_solver_checks.csv',index=False)
print(len(a),'checks');print(a.select_dtypes('number').max().to_string())
def sci(x):
    m,e=f'{x:.2e}'.split('e');return rf'{m}\times10^{{{int(e)}}}'
(R/'independent_results.tex').write_text(rf'''In the {len(a)} independent-solver comparisons, terminal and day-168 point classifications, command-change counts, and sustained-suppression times on the reporting grid all agreed. The maximum absolute mean-command difference was ${sci(a.abs_mean_action_error.max())}$ and the largest excess-log-burden difference was ${sci(a.abs_log_burden_error.max())}$ log-copy-days. This provides a cross-implementation check for selected policies and parameter vectors; it does not validate the biological models or every simulation.''')
