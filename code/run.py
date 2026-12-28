"""Counterfactual simulations; units cells/uL, RNA copies/mL, days."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from numba import njit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; L=50.; H=365.; SEEDS=(5,17,29,41,53)
# p: s,d,b,delta,k,c,r,cap,sm,dm,bm,di,km,alpha,q,mu
@njit(cache=True)
def rhs(x,p,a,m):
    s,d,b,de,k,c,r,cap,sm,dm,bm,di,km,al,q,mu=p
    u=cap*a; T,I,V,M,J=x; z=np.zeros(5)
    if m==2:
        z[0]=s-d*T-b*T*V; z[1]=b*T*V-de*I; z[2]=(1-u)*(k*I+km*J)-c*V
        z[3]=sm-dm*M-bm*M*V; z[4]=bm*M*V-di*J
    elif m==3:
        z[0]=s-d*T-b*T*(V+J); z[1]=(1-mu)*b*T*V-de*I; z[2]=(1-u)*k*I-c*V
        z[3]=b*T*(J+mu*V)-de*M; z[4]=(1-al*u)*q*k*M-c*J
    else:
        f=b*T*V*(1-u if m==1 else 1.)
        z[0]=s-d*T-f; z[1]=f-de*I+r; z[2]=(1-u if m==0 else 1.)*k*I-c*V
    return z
@njit(cache=True)
def step(x,p,a,m,h):
    f=rhs(x,p,a,m); g=rhs(x+h*f/2,p,a,m); j=rhs(x+h*g/2,p,a,m); l=rhs(x+h*j,p,a,m)
    return x+h*(f+2*g+2*j+l)/6
@njit(cache=True)
def load(x,m): return max(0.,x[2]+(x[4] if m==3 else 0.))
@njit(cache=True)
def predict(x,p,m,prev,h,w):
    best=1e100; ba=1.
    for i in range(21):
        a=i/20.; z=x.copy(); cost=0.
        for j in range(int(round(56/h))):
            z=step(z,p,a,m,h); cost+=max(0.,np.log10(max(load(z,m),1e-20)/L))**2*h/56
        cost=w*cost+a+0.02*abs(a-prev)
        if cost<best: best=cost; ba=a
    return ba
@njit(cache=True)
def evidence_update(cmd,debt,y,prev,limit):
    """One evidence-budget update, shared by simulation and clinical replay."""
    forced=0
    if y>limit and cmd<1.-1e-10:
        severity=min(1.,max(0.,np.log10(y/limit)))
        debt+=1.+severity
        if y>0.5*prev or debt>=2.:
            if y<=0.5*prev: forced=1
            cmd=min(1.,cmd+0.1+0.1*severity); debt=0.
    return cmd,debt,forced

@njit(cache=True)
def sim(x,p,m,kind,start,du,interval,deadline,noise,delays,visits,h,days,w):
    a=start; cmd=a; pending=-1; prev=0.; k=0; nxt=0
    n=int(round(days/h)); area=0.; burden=0.; high=0.; lastbad=0; first=-1.; sup168=0.; v168=0.; changes=0
    debt=0.; prevtrue=L; prevtime=0.; induced=0; missed=0; forced=0; pre_cap_detect=0; pre_cap_evidence=0.; mn=1e100; trace=np.zeros((int(days)+1,3)); trace[0]=np.array([load(x,m),a,x[0]])
    for j in range(n):
        t=j*h
        if pending==j: a=cmd; pending=-1
        if kind!=0 and j==nxt:
            y=load(x,m)*10**noise[k]; old=cmd
            if k>0:
                if kind==3: cmd=predict(x,p,m,a,max(h,0.05),w)
                elif kind==5:
                    # Output-only log-linear one-move predictor; no patient parameters or true state.
                    if y>L:
                        ell=np.log10(y/L); slope=(ell-np.log10(prev/L))/(t-prevtime)
                        best=1e100
                        for ii in range(21):
                            candidate=ii/20.; rate=slope-0.1*(candidate-a)
                            cost=candidate+0.02*abs(candidate-a)
                            for jj in range(1,57): cost+=w*max(0.,ell+rate*jj)**2/56.
                            if cost<best: best=cost; cmd=candidate
                elif kind==4:
                    if y>L and cmd<1.-1e-10:
                        pre_cap_detect+=1; pre_cap_evidence+=1.+min(1.,np.log10(y/L))
                    cmd,debt,bforced=evidence_update(cmd,debt,y,prev,L); forced+=bforced
                elif deadline>0 and t>=deadline and y>L: cmd=1.
                elif y>L and (kind==2 or y>0.5*prev): cmd=min(1.,cmd+du)
                if kind==1 and old<1.-1e-10 and deadline==0:
                    trueflag=load(x,m)>L and load(x,m)>0.5*prevtrue
                    noisyflag=y>L and y>0.5*prev
                    if noisyflag and not trueflag: induced+=1
                    if trueflag and not noisyflag: missed+=1
            if abs(cmd-old)>1e-10:
                changes+=1; pending=j+int(round(delays[k]/h))
                if pending==j: a=cmd; pending=-1
            prev=max(y,L); prevtrue=max(load(x,m),L); prevtime=t; nxt=j+int(round((interval+visits[k])/h)); k+=1
        z=step(x,p,a,m,h); mn=min(mn,np.min(z)); v0=load(x,m); v=load(z,m)
        area+=a*h; burden+=(max(0.,np.log10(max(v0,1e-20)/L))+max(0.,np.log10(max(v,1e-20)/L)))*h/2
        high+=h*((1. if v0>=200. else 0.)+(1. if v>=200. else 0.))/2
        if v>L: lastbad=j+1
        if first<0 and v<=L: first=(j+1)*h
        if j+1==int(round(168/h)): v168=v; sup168=(1. if v<=L else 0.)
        x=z
        if (j+1)%int(round(1/h))==0: trace[int(round((j+1)*h))]=np.array([v,a,x[0]])
    stable=(lastbad+1)*h if load(x,m)<=L and lastbad<n else np.nan
    return np.array([(1. if load(x,m)<=L else 0.),sup168,area/days,area*p[7]/days,first if first>=0 else np.nan,stable,burden,high,load(x,m),v168,changes,mn,a,induced,missed,forced,pre_cap_detect,pre_cap_evidence]),trace

def pack(s,d,b,de,k,c,r=0,cap=1,extra=None):
    return np.array([s,d,b,de,k,c,r,cap,*(extra or [0.,1.,0.,1.,0.,1.,1.,0.])],float)
def initial(p,m):
    s,d,b,de,k,c,r,cap,sm,dm,bm,di,km,al,q,mu=p
    if m==2:
        def fun(v): return k*b*s/(de*(d+b*v))+km*bm*sm/(di*(dm+bm*v))-c
        v=brentq(fun,0,1e9); t=s/(d+b*v); M=sm/(dm+bm*v)
        return np.array([t,b*t*v/de,v,M,bm*M*v/di])
    if m==3:
        t=de*c/((1-mu)*b*k); vt=(s-d*t)/(b*t); rat=q*mu/(1-mu-q); v=vt/(1+rat); vr=vt-v
        return np.array([t,c*v/k,v,c*vr/(q*k),vr])
    if r>0:
        def fun(v):return b*s*v/(d+b*v)+r-de*c*v/k
        v=brentq(fun,0,1e10); t=s/(d+b*v); return np.array([t,c*v/k,v,0.,0.])
    t=de*c/(b*k); i=(s-d*t)/de; return np.array([t,i,k*i/c,0.,0.])
def cohorts():
    st=pd.read_csv(ROOT/'data/stafford_table2.csv'); lu=pd.read_csv(ROOT/'data/luo_table2.csv')
    staff=[(str(int(z.patient)),pack(10*z.d,z.d,z.beta_times_1000*0.5e-6,z.delta,z.production*2000,3),0) for z in st.itertuples()]
    auto=[]; ideal=[]
    for z in lu.itertuples():
        s,d,b,de,k,r,cap=10**np.array([z.log_s,z.log_d,z.log_beta,z.log_delta,z.log_p,z.log_r,z.log_eta]);
        auto.append((str(int(z.patient)),pack(s,d,b,de,k,18.8,r,cap),1)); ideal.append((str(int(z.patient)),pack(s,d,b,de,k,18.8,r,1),1))
    rng=np.random.default_rng(2026); syn=[]; mac=[]; res=[]
    while len(syn)<100:
        s,d,b,de,k,c=np.array([9,.009,4e-9,.3,80000,.6])*rng.uniform(.7,1.3,6)
        if b*k*s/(d*de*c)<=1.05:continue
        id=str(len(syn)+1); syn.append((id,pack(s,d,b,de,k,c),0))
        res.append((id,pack(s,d,b,de,k,c,extra=[0,1,0,1,0,rng.uniform(.2,.6),rng.uniform(.6,.95),3e-5]),3))
    while len(mac)<100:
        s,d,b,de,k,c,sm,dm,bm,di,km=np.array([10,.02,2.4e-8,.24,100000,2.4,3,.1,8e-10,.2,20000])*rng.uniform(.7,1.3,11)
        if (b*k*s/(d*de*c)+bm*km*sm/(dm*di*c))<=1.05:continue
        mac.append((str(len(mac)+1),pack(s,d,b,de,k,c,extra=[sm,dm,bm,di,km,1,1,0]),2))
    return {'AutoVac capped':auto,'AutoVac ideal':ideal,'Stafford':staff,'Synthetic basic':syn,'Macrophage':mac,'Resistance':res}
POL=[('Constant 0.7',0,.7,0,28,0,0),('Constant 0.8',0,.8,0,28,0,0),('Constant 0.9',0,.9,0,28,0,0),('Constant 0.95',0,.95,0,28,0,0),('Constant 1',0,1.,0,28,0,0),('V4 monthly',1,.3,.1,28,0,0),('Fast',1,.6,.2,14,0,0),('Always step',2,.6,.2,14,0,0),('Guarded',1,.6,.2,14,84,0),('Predictive w=1',3,.6,0,14,0,1.),('Predictive w=10',3,.6,0,14,0,10.),('Evidence budget',4,.6,.1,14,0,0),('Trend predictive w=1',5,.6,0,14,0,1.),('Trend predictive w=10',5,.6,0,14,0,10.)]
COL=['end_supp','week24_supp','mean_action','mean_efficacy','first_day','sustained_day','log_burden','days_above200','end_V','week24_V','changes','min_state','final_action','noise_induced','noise_missed','budget_forced','pre_cap_detect','pre_cap_evidence']
def run_one(x,p,m,pol,seed,dt,scenario='bounded',days=H):
    name,kind,a,du,it,deadline,w=pol; rng=np.random.default_rng(seed)
    noise=rng.uniform(-.2,.2,200) if scenario!='gaussian' else rng.normal(0,.2,200)
    if scenario=='exact':noise*=0
    delays=rng.integers(0,4,200).astype(float) if scenario=='irregular' else np.zeros(200)
    visits=rng.integers(-3,4,200).astype(float) if scenario=='irregular' else np.zeros(200)
    r,tr=sim(x.copy(),p,m,kind,a,du,it,deadline,noise,delays,visits,dt,days,w)
    assert np.isfinite(r[[0,1,2,3,6,7,8,9,10,11,12,13,14,15,16,17]]).all() and r[11]>-1e-7
    if kind==4:
        assert r[10]<=4 and r[16]<=8 and r[17]<=16+1e-10
        if r[12]<1.-1e-10: assert r[16]<=7
    return r,tr

def run_group(item):
    group,patients=item
    rows=[]; tracks={}; check=[]; ps=[]
    if True:
        real=len(patients)==10
        for pid,p,m in patients:
            x=initial(p,m); ps.append([group,pid,m,*p,*x])
            assert np.max(np.abs(rhs(x,p,0.,m)))<1e-5, (group,pid,rhs(x,p,0.,m))
            for pol in POL if real else POL[:9]+[POL[11]]:
                for seed in ((SEEDS if pol[1] in (1,2,4,5) else (5,)) if real else (5,)):
                    r,tr=run_one(x,p,m,pol,seed,.05)
                    assert np.isfinite(r[[0,1,2,3,6,7,8,9,10,11,12,13,14,15]]).all() and r[11]>-1e-7,(group,pid,pol[0],r[11]); rows.append([group,pid,pol[0],seed,'bounded',*r])
                    if real and seed==5 and pol[0] in ('Constant 1','Fast','Always step','Evidence budget'):tracks[(group,pid,pol[0])]=tr
                if real and pol[0] in ('Constant 1','Fast','Guarded','Evidence budget'):
                    r1,_=run_one(x,p,m,pol,5,.05); r2,_=run_one(x,p,m,pol,5,.025)
                    check.append([group,pid,pol[0],abs(r1[2]-r2[2]),abs(r1[5]-r2[5]),abs(r1[8]-r2[8]),int(r1[0]==r2[0])])
            if real:
                for scenario in ('gaussian','irregular','exact'):
                    for pol in (POL[5],POL[6],POL[8],POL[11]):
                        for seed in (SEEDS if scenario!='exact' else (5,)):
                            r,_=run_one(x,p,m,pol,seed,.05,scenario); assert r[11]>-1e-7; rows.append([group,pid,pol[0],seed,scenario,*r])
        print('completed',group,flush=True)
    return rows, tracks, check, ps

def main():
    from concurrent.futures import ProcessPoolExecutor
    groups=cohorts(); rows=[]; tracks={}; check=[]; ps=[]
    pid,p,m=groups['Stafford'][0]; run_one(initial(p,m),p,m,POL[6],5,.05,days=1.)
    with ProcessPoolExecutor(max_workers=6) as pool:
        for rr,tt,cc,pp in pool.map(run_group,groups.items()):
            rows.extend(rr); tracks.update(tt); check.extend(cc); ps.extend(pp)
    df=pd.DataFrame(rows,columns=['cohort','patient','policy','seed','scenario']+COL);df.to_csv(ROOT/'results/patient_runs.csv',index=False)
    pd.DataFrame(ps,columns=['cohort','patient','model','s','d','beta','delta','p','c','r','cap','sm','dm','bm','di','km','alpha','q','mu','T0','I0','V0','M0','J0']).to_csv(ROOT/'results/model_parameters.csv',index=False)
    pd.DataFrame(check,columns=['cohort','patient','policy','abs_mean_action_error','abs_sustained_day_error','abs_terminal_V_error','same_terminal_class']).to_csv(ROOT/'results/convergence.csv',index=False)
    df['sustained84']=df.sustained_day.le(84).astype(float);df['sustained168']=df.sustained_day.le(168).astype(float);df['restricted_day']=df.sustained_day.fillna(H).clip(upper=H)
    agg=df.groupby(['cohort','scenario','policy']).agg(end=('end_supp','mean'),week24=('week24_supp','mean'),stable84=('sustained84','mean'),stable168=('sustained168','mean'),a=('mean_action','mean'),eff=('mean_efficacy','mean'),time=('restricted_day','mean'),burden=('log_burden','mean'),high=('days_above200','mean'),terminal=('end_V','median'),changes=('changes','mean')).reset_index();agg.to_csv(ROOT/'results/summary.csv',index=False)
    plot(agg,tracks)

def plot(agg,tracks):
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,ax=plt.subplots(1,3,figsize=(11,4))
    for a,g in zip(ax,('AutoVac capped','AutoVac ideal','Stafford')):
        d=agg[(agg.cohort==g)&(agg.scenario=='bounded')]; cc=d[d.policy.str.startswith('Constant')].sort_values('a');a.plot(cc.a,cc.stable168,'o-',color='0.5',label='Constant grid')
        for name,mark in [('V4 monthly','s'),('Fast','^'),('Always step','v'),('Guarded','D'),('Predictive w=1','P'),('Predictive w=10','X'),('Evidence budget','*'),('Trend predictive w=10','h')]:
            r=d[d.policy==name].iloc[0]; a.scatter(r.a,r.stable168,marker=mark,s=45,label=("Monthly" if name=="V4 monthly" else name))
        a.set(title=g,xlabel='Mean normalized action',ylim=(-.05,1.05));a.grid(alpha=.2)
    ax[0].set_ylabel('Sustained suppression by day 168');handles,labels=ax[-1].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',ncols=4,fontsize=8);fig.tight_layout(rect=(0,.13,1,1));fig.savefig(ROOT/'figures/tradeoff.pdf');plt.close(fig)
    fig,ax=plt.subplots(2,2,figsize=(8,5.5),sharex=True,constrained_layout=True)
    for j,g in enumerate(('AutoVac capped','Stafford')):
        for pol in ('Constant 1','Fast','Always step','Evidence budget'):
            data=np.array([v for (c,p,n),v in tracks.items() if c==g and n==pol]);t=np.arange(len(data[0]));med=np.median(data[:,:,0],axis=0);ax[0,j].semilogy(t,np.maximum(med,.01),label=("Monthly" if pol=="V4 monthly" else pol));ax[1,j].plot(t,np.mean(data[:,:,1],axis=0),label=("Monthly" if pol=="V4 monthly" else pol))
        ax[0,j].axhline(L,ls='--',color='0.4',lw=.8);ax[0,j].set_title(g);ax[1,j].set_xlabel('Days');ax[1,j].set_ylim(.55,1.03)
    ax[0,0].set_ylabel('Median RNA copies/mL');ax[1,0].set_ylabel('Mean normalized action');ax[0,1].legend(fontsize=8);fig.savefig(ROOT/'figures/trajectories.pdf');plt.close(fig)
if __name__=='__main__':main()
