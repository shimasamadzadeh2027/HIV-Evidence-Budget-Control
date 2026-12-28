"""Deterministic and randomized tests of the implemented evidence-budget update."""
import numpy as np
from run import evidence_update
L=50.
def check(seq):
    a=.6;debt=0.;prev=max(L,seq[0]);n=0;score=0.;changes=0
    for y in seq[1:]:
        old=a
        if y>L and a<1-1e-10:
            n+=1;score+=1+min(1,np.log10(y/L))
        a,debt,_=evidence_update(a,debt,y,prev,L)
        assert .6<=a<=1. and a>=old and 0<=debt<2.
        if a>old+1e-10:changes+=1
        prev=max(L,y)
        if a>=1-1e-10:break
    assert changes<=4 and n<=8 and score<=16+1e-10
    if a<1-1e-10:assert n<=7
    return n
cases=[[1e8]+[L/2]*100,[1e8]+[L+1,L/2]*100,[1e8]+list(np.geomspace(1e7,L+1,100)),[1e8]*100,[L]+[L+1]*100]
rng=np.random.default_rng(42)
for i in range(1000):cases.append(10**rng.uniform(0,9,100))
for seq in cases:check(seq)
print(f'Policy tests passed: {len(cases)} deterministic/randomized sequences.')
