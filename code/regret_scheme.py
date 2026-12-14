#!/usr/bin/env python3
"""Exact arithmetic implementation of the fixed-n additive regret scheme."""
import argparse
import itertools
import json
from fractions import Fraction as Q
from pathlib import Path

def prod(seq):
    ans = Q(1)
    for x in seq:
        ans *= x
    return ans

def mass(p, mask):
    return prod(v if mask & (1 << i) else 1-v for i,v in enumerate(p))

def coeffs(pay, p):
    n = len(p)
    rows = range(1,1<<n)
    g = tuple(sum(mass(p,m)*pay[m][i] for m in rows) for i in range(n))
    s = mass(p,0)
    q, w, t = [], [], []
    for i in range(n):
        bit = 1<<i
        pc = p[:i]+(Q(0),)+p[i+1:]
        pq = p[:i]+(Q(1),)+p[i+1:]
        q.append(sum(mass(pq,m)*pay[m][i] for m in rows if m&bit))
        w.append(sum(mass(pc,m)*pay[m][i] for m in rows if not m&bit))
        t.append(mass(pc,0))
    return g,s,tuple(q),tuple(w),tuple(t)

def step(co, v):
    g,s,q,w,t=co
    n=len(g)
    return tuple(g[i]+s*v[i] for i in range(n))+tuple(
        max(q[i],w[i]+t[i]*v[n+i]) for i in range(n))

def base(pay):
    n=len(pay[0])
    return (Q(0),)*n+tuple(max(Q(0),pay[1<<i][i]) for i in range(n))

def evaluate(pay, calendar):
    z=base(pay)
    for p in reversed(calendar):
        z=step(coeffs(pay,p),z)
    return z

def regret(v):
    n=len(v)//2
    return max(v[n+i]-v[i] for i in range(n))

def nearest(x,h):
    # h divides 1; ties go to the upper center.
    return h*((x/h+Q(1,2))//1)

def layers(pay, allowed, rates, K, h, budget=None):
    n=len(pay[0])
    grid=[]
    for mask in allowed:
        actors=[i for i in range(n) if mask&(1<<i)]
        for positive in itertools.product(rates[1:],repeat=len(actors)):
            p=[Q(0)]*n
            for i,v in zip(actors,positive):
                p[i]=v
            p=tuple(p)
            grid.append((p,coeffs(pay,p)))
            if budget is not None and len(grid)>budget:
                raise RuntimeError("Budget exhausted building products; no lower certificate.")
    z=tuple(nearest(x,h) for x in base(pay))
    keep=[{z: None}]
    best=(regret(z),0,z)
    transitions=0
    for k in range(1,K+1):
        cur={}
        for v in keep[-1]:
            for p,co in grid:
                transitions+=1
                if budget is not None and transitions>budget:
                    raise RuntimeError("Budget exhausted building layers; no lower certificate.")
                x=tuple(nearest(t,h) for t in step(co,v))
                cur.setdefault(x,(p,v))
        keep.append(cur)
        for v in cur:
            if regret(v)<best[0]:
                best=(regret(v),k,v)
    value,d,z=best
    calendar=[]
    while d:
        p,z=keep[d][z]
        calendar.append(p)
        d-=1
    return value, calendar, [len(layer) for layer in keep]

def parameters(n,a):
    if not 0<a<=1:
        raise ValueError("Tolerance must lie in (0,1].")
    ceil=lambda x:-((-x)//1)
    theta=a/1024
    K=ceil((2*n+1)*((n+1)/theta+2)+2)
    mu=a/(128*n)
    zeta=a/(512*n*(K+1))
    h=Q(1,ceil(128*(K+1)/a))
    return K,mu,zeta,h

def alphabet(mu,zeta):
    rr=[Q(0),Q(1)]
    q=1-mu
    while q>=zeta:
        rr.append(q)
        q*=1-mu
    return rr

def normalize_data(path):
    d=json.loads(Path(path).read_text())
    n=d["players"]
    if n<1: raise ValueError("At least one player required.")
    pay={int(k):tuple(map(Q,v)) for k,v in d["rewards"].items()}
    if set(pay)!=set(range(1<<n)) or any(len(v)!=n for v in pay.values()):
        raise ValueError("All coalition masks including Never must be given.")
    never=pay[0]
    pay={m:tuple(x-never[i] for i,x in enumerate(v)) for m,v in pay.items()}
    scale=max(Q(1),*(abs(x) for v in pay.values() for x in v))
    pay={m:tuple(x/scale for x in v) for m,v in pay.items()}
    allowed=sorted(set(d.get("allowed",range(1<<n))))
    if not allowed or any(not 0<=m<1<<n for m in allowed) or any(
        (m&s)==s and s not in allowed
        for m in allowed for s in range(1<<n)):
        raise ValueError("Input allowed masks must be nonempty and downward closed.")
    return n,pay,allowed,scale

def solve(path,a,budget):
    n,pay,allowed,scale=normalize_data(path)
    K,mu,zeta,h=parameters(n,a)
    rr=alphabet(mu,zeta)
    value,cal,counts=layers(pay,allowed,rr,K,h,budget)
    lo=max(Q(0),value-a/2)
    hi=regret(evaluate(pay,cal))
    assert 0<=lo<=hi and hi-lo<a
    return {
        "normalized_lower":str(lo),"normalized_upper":str(hi),
        "original_lower":str(scale*lo),"original_upper":str(scale*hi),
        "layers":K,"alphabet_size":len(rr),"center_counts":counts,
        "calendar":[list(map(str,p)) for p in cal],"tail":"all wait"
    }

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("game")
    p.add_argument("--tolerance",default="1",help="Rational normalized additive tolerance.")
    p.add_argument("--budget",type=int,default=100000,
                   help="Abort without certificate after this many transitions; 0 means no cap.")
    opts=p.parse_args()
    try:
        print(json.dumps(solve(opts.game,Q(opts.tolerance),opts.budget or None),indent=2))
    except RuntimeError as e:
        p.exit(2,str(e)+"\n")
