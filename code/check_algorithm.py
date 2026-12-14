#!/usr/bin/env python3
"""Finite-date evaluation by enumeration; checks the backward evaluation, a compression control and the DP."""
from fractions import Fraction as Q
from itertools import product
import random
from regret_scheme import coeffs, layers, evaluate, regret, nearest, mass, parameters

def direct(pay, cal):
    """Enumerate the honest coalition law and every unilateral first-quit date."""
    n=len(pay[0])
    never=(Q(0),)*n
    def law(days):
        ans=[Q(0)]*(1<<n)
        survive=Q(1)
        for day in days:
            for mask in range(1,1<<n):
                ans[mask]+=survive*mass(day,mask)
            survive*=mass(day,0)
        ans[0]=survive
        return tuple(ans)
    def value(l,i):
        return sum(l[j]*pay[j][i] for j in range(1<<n))
    h=law(cal)
    v=tuple(value(h,i) for i in range(n))
    best=[]
    for i in range(n):
        tests=[]
        for when in range(len(cal)+2):
            out=[]
            for t in range(len(cal)+1):
                p=list(cal[t] if t<len(cal) else never)
                p[i]=Q(t==when)
                out.append(tuple(p))
            tests.append(value(law(out),i))
        best.append(max(tests))
    return (v+tuple(best),h)

def compress(cal, theta):
    # Exact greedy threshold comparisons are unnecessary for this control.
    # Consecutive pairs will be used only after the square-root ledger is
    # certified by a rational upper bound on actual survival decrements.
    chunks=[cal[t:t+2] for t in range(0,len(cal),2)]
    new=[]
    n=len(cal[0])
    for chunk in chunks:
        assert sum(sum(p) for p in chunk) <= theta
        # 1-sqrt(1-q)<=q: the tested subset-specific clock drops <=theta.
        for i in range(n):
            surv=Q(1)
            for p in chunk: surv*=1-p[i]
            if surv<1:
                slot=[Q(0)]*n
                slot[i]=1-surv
                new.append(tuple(slot))
    return new

rng=random.Random(104981)
for n in range(1,5):
    for _ in range(35):
        pay={m:tuple(Q(rng.randint(-5,5),5) if m else Q(0) for _ in range(n))
             for m in range(1<<n)}
        cal=[tuple(Q(rng.randrange(5),4) for _ in range(n)) for _ in range(5)]
        assert evaluate(pay,cal)==direct(pay,cal)[0]
        pp=[tuple(Q(rng.randrange(4),1024) for _ in range(n)) for _ in range(12)]
        theta=Q(1,32)
        cp=compress(pp,theta)
        v,law=direct(pay,pp)
        w,newlaw=direct(pay,cp)
        assert max(abs(a-b) for a,b in zip(v,w))<=72*theta
        tv=sum(abs(a-b) for a,b in zip(law,newlaw))/2
        assert tv<=32*theta and all(sum(x>0 for x in p)==1 for p in cp)
print("PASS 140 arbitrary-calendar exact deviation evaluations and 140 compression checks")

# A small but exhaustive lattice control of the DP/witness machinery.
pay={0:(Q(0),Q(0)),1:(Q(1,2),Q(-1,2)),
     2:(Q(-1,2),Q(3,4)),3:(Q(1),Q(1))}
for allowed in ([0,1,2],[0,1,2,3]):
    n,K,h=2,4,Q(1,128)
    rates=(Q(0),Q(1),Q(1,2))
    val,cal,counts=layers(pay,allowed,rates,K,h)
    products=[p for p in product(rates,repeat=n)
              if sum((1<<i) for i,x in enumerate(p) if x>0) in allowed]
    exact=min(regret(direct(pay,p)[0]) for d in range(K+1)
              for p in product(products,repeat=d))
    assert abs(exact-val)<=2*(K+1)*h
    assert abs(regret(direct(pay,cal)[0])-val)<=2*(K+1)*h
    for p in cal: assert p in products
print("PASS exhaustive small DP, direct-deviation comparison, and reconstructed witness")
