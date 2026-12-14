#!/usr/bin/env python3
"""Exact checks for the grand-coalition forcing appendix (standard library only).

Uses rational arithmetic and polynomial remainders, not a numerical Nash
solver. The continuum sure-face exclusion is the analytic ratio argument
in the appendix; this script checks its explicit rational margins, all
literal payoff identities, and the sharp probability at the algebraic root.
For n >= 4 it also evaluates, in exact arithmetic, the regret of the
stationary product at a rational approximation of the algebraic root
(bisection to 200 binary digits); the regret is below 1e-30 in every case.
"""
from fractions import Fraction as F
from math import comb
from itertools import permutations
import argparse

def add(*polys):
    out = [F(0)] * max(map(len, polys), default=0)
    for p in polys:
        for i, x in enumerate(p):
            out[i] += x
    return trim(out)

def trim(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    return p

def scale(a, p):
    return trim([a*x for x in p])

def mul(p, q):
    if not p or not q:
        return []
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return trim(out)

def shift(p, k):
    return [F(0)] * k + list(p)

def evaluate(p, x):
    y = F(0)
    for a in reversed(p):
        y = y*x+a
    return y

def remainder(p, q):
    p, q = trim(p), trim(q)
    assert q
    while len(p) >= len(q) and p:
        p = add(p, scale(-p[-1]/q[-1], shift(q,len(p)-len(q))))
    return p

def prod(xs):
    out = F(1)
    for x in xs:
        out *= x
    return out

def grand_weight(n, lam):
    return lam**n/((1+lam)**n-1)

def weighted_parameters(n, lam):
    assert n >= 4 and lam > 0
    m = n-1
    x = [lam/m]
    for k in range(1,m):
        x.append((k*x[-1]+lam**k+lam**(k+1))/(m-k))
    bbar = [F(0)] + [F(1,m*comb(m-1,k)) for k in range(1,m)]
    d0 = min(lam**k for k in range(1,m))
    gamma = bbar[m-2]/x[m-2]-bbar[m-1]/x[m-1]
    assert gamma > 0
    xm,xp,B = min(x),max(x),max(bbar)
    amp = (m-2)*(2*B/xm+2*B*xp/xm**2)/d0
    zeta = min(F(1,100), gamma/(8*amp))
    assert 0 < zeta and amp*zeta < gamma/4
    b = [(lam**m+zeta)*v for v in bbar]
    c = [F(0),-lam-(lam**m+zeta)/m]
    c.extend(-lam**k for k in range(2,m))
    c.append(zeta)
    assert len(c)==m+1
    assert all(c[k] <= -d0 for k in range(1,m))
    assert all(b[k]/x[k] > b[k+1]/x[k+1] for k in range(1,m-1))
    for k in range(m):
        closed = (lam+sum(comb(m,j)*(lam**j+lam**(j+1))
                          for j in range(1,k+1)))/m
        assert comb(m-1,k)*x[k] == closed
    return b,c,x,zeta

def weighted_table(n, lam, b, c, x):
    m = n-1
    full = (1 << n)-1
    aux={}
    for mask in range(1,full+1):
        values=[]
        for i in range(n):
            own = bool(mask & (1 << i))
            others=mask & ~(1 << i)
            k=(others & ((1 << m)-1)).bit_count()
            if i==m:
                wait=c[k]
            else:
                wait=-b[k]-x[k] if others & (1 << m) else b[k]
            values.append(-wait if own else wait)
        aux[mask]=tuple(values)
    return aux,{s:tuple(x/lam**s.bit_count() for x in row)
                for s,row in aux.items()}

def three_table():
    aux={}
    for mask in range(1,8):
        row=[]
        for i in range(3):
            own=bool(mask & (1 << i))
            others=mask & ~(1 << i)
            if not others:
                w=F(0)
            elif i==2:
                w=F(-2) if others.bit_count()==1 else F(1)
            else:
                has_B=bool(others & 4)
                has_A=bool(others & 3)
                w=F(-7,2) if has_B and has_A else F(-1,2) if has_B else F(1)
            row.append(-w if own else w)
        aux[mask]=tuple(row)
    return aux

def mark_probability(mask, probs, excluded=None):
    return prod(p if mask & (1 << j) else 1-p
                for j,p in enumerate(probs) if j!=excluded)

def raw_scores(table, i, probs):
    wait=quit=F(0); e=F(0)
    for s in range(1 << len(probs)):
        if s & (1 << i):
            continue
        mass=mark_probability(s,probs,i)
        if s:
            e+=mass
            wait+=mass*table[s][i]
        quit+=mass*table[s | (1 << i)][i]
    return wait,quit,e

def identity_checks(n,lam,aux,table):
    full=(1 << n)-1
    assert set(aux)==set(table)==set(range(1,full+1))
    for i in range(n):
        assert sum(aux[s][i] for s in aux)==0
        assert table[1 << i][i]==0
        for s in range(1,full+1):
            if not s & (1 << i):
                assert aux[s | (1 << i)][i]==-aux[s][i]
                assert table[s | (1 << i)][i]==-table[s][i]/lam
                secure=lam/(1+lam)
                assert (1-secure)*table[s][i]+secure*table[s | (1 << i)][i]==0
    for s in range(1,full):
        assert sum(aux[s]) == -lam**s.bit_count()
        assert sum(table[s]) == -1
    assert sum(aux[full])==(1+lam)**n-1-lam**n
    assert (sum(table[full])+1)*grand_weight(n,lam)==1
    shift_cash=1+max(F(1),*(abs(v) for rr in table.values() for v in rr))
    assert all(v+shift_cash>0 for rr in table.values() for v in rr)
    assert n*shift_cash-1>0  # Never coefficient in the exact inequality.

    # Includes actual boundary bits: odds transformation involves no infinity.
    trials=[tuple(F(j+1,n+2) for j in range(n)),
            tuple(F(1) if j==0 else F(0) if j==1 else F(1,3)
                  for j in range(n))]
    for p in trials:
        p_hat=tuple(z/(lam*(1-z)+z) for z in p)
        for i in range(n):
            af,aq,_=raw_scores(table,i,p)
            tf,tq,_=raw_scores(aux,i,p_hat)
            factor=prod(1-z+z/lam for j,z in enumerate(p) if j!=i)
            assert af==factor*tf and aq==factor*tq/lam and factor>0

def weighted_stationarity(n,lam,b,c,x,zeta):
    m=n-1
    cp=[F(comb(m,k))*c[k] for k in range(m+1)]
    assert cp[-1]>0 and all(v<0 for v in cp[1:-1])
    # cp(r)/r**m strictly increases for r>0 by the coefficient signs.
    lo=m*lam**(m-1)/zeta
    assert evaluate(cp,lo)<0
    hi=2*lo
    while evaluate(cp,hi)<=0:
        hi*=2
    for _ in range(24):
        med=(lo+hi)/2
        if evaluate(cp,med)<0:
            lo=med
        else:
            hi=med
    assert evaluate(cp,lo)<0<=evaluate(cp,hi)
    # Unnormalized U,V; intermediate B odds = U/(U+V).
    U=[comb(m-1,k)*b[k] for k in range(m)]
    V=[comb(m-1,k)*x[k] for k in range(m)]
    UV=add(U,V)
    assert evaluate(U,lo)>0 and evaluate(V,lo)>0
    peer_prod=[F(comb(m,k))*lam**k for k in range(m+1)] # (1+lambda*r)^m
    peer_exit=add(peer_prod,[F(-1)])
    den=add(mul(peer_exit,UV),scale(lam,mul(peer_prod,U)))
    # Grand probability = lambda**n*r**m*U/den. Verify its value as an
    # algebraic identity at the true root, not by rounding the root.
    cross=add(scale((1+lam)**n-1,shift(U,m)),scale(-1,den))
    assert remainder(cross,cp)==[]
    return lo,hi

def stationary_equilibrium_check(n,lam,b,c,x,zeta,table,steps=200):
    """Evaluate the stationary product of the appendix at a rational approximation of the root.

    The common intermediate odds r of the A players is bracketed to width 2^-steps (relative to the
    initial bracket); B's intermediate odds is U/(U+V), i.e. its intermediate quit probability is
    U/(2U+V); actual odds are lambda times the intermediate odds. For the resulting stationary
    product every player's honest value and best reply are computed exactly in closed form
    (against a stationary product with positive peer hazard the best reply is quitting now or
    waiting forever), so the printed regret is the exact regret of that rational product."""
    m=n-1
    cp=[F(comb(m,k))*c[k] for k in range(m+1)]
    lo=m*lam**(m-1)/zeta
    hi=2*lo
    while evaluate(cp,hi)<=0:
        hi*=2
    for _ in range(steps):
        med=(lo+hi)/2
        if evaluate(cp,med)<0:
            lo=med
        else:
            hi=med
    r=(lo+hi)/2
    U=sum(comb(m-1,k)*b[k]*r**k for k in range(m))
    V=sum(comb(m-1,k)*x[k]*r**k for k in range(m))
    odds=[lam*r]*m+[lam*U/(U+V)]
    probs=tuple(o/(1+o) for o in odds)
    s=prod(1-p for p in probs)
    regret=None
    worst_score=F(0)
    for i in range(n):
        wait,quit,e=raw_scores(table,i,probs)
        assert e>0
        worst_score=max(worst_score,abs(wait),abs(quit))
        honest=(probs[i]*quit+(1-probs[i])*wait)/(1-s)
        best=max(quit,wait/e)
        g=best-honest
        regret=g if regret is None else max(regret,g)
    grand=prod(probs)/(1-s)
    tiny=F(1,10**30)
    assert 0<=regret<tiny and worst_score<tiny
    assert abs(grand-grand_weight(n,lam))<tiny
    assert all(0<p<1 for p in probs)
    return probs,regret,grand

def det(M):
    total=F(0)
    n=len(M)
    for pp in permutations(range(n)):
        parity=sum(pp[i]>pp[j] for i in range(n) for j in range(i+1,n))
        total+=(-1)**parity * prod(M[i][pp[i]] for i in range(n))
    return total

def check_three():
    p0=three_table()
    identity_checks(3,F(1),p0,p0)
    p=(F(4,5),F(4,5),F(8,37))
    assert all(raw_scores(p0,i,p)[:2]==(0,0) for i in range(3))
    assert prod(p)/(1-prod(1-x for x in p))==F(1,7)
    # Exact log-odds derivatives of the unnormalized W polynomial.
    odds=tuple(x/(1-x) for x in p)
    J=[[sum(p0[s][i]*prod(odds[j] for j in range(3) if s&(1<<j))
            for s in p0 if not s&(1<<i) and s&(1<<k))
        for k in range(3)] for i in range(3)]
    assert J==[[0,F(4,29),-4],[F(4,29),0,-4],[8,8,0]]
    assert det(J)==F(-256,29)
    sure=(F(1),F(2,3),F(2,9))
    assert [raw_scores(p0,i,sure)[0] for i in range(3)]==[F(-1,27),0,0]
    print("n=3: exact terminal sums, regular interior optimum and mixed sure anchor pass")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-n",type=int,default=6,
                    help="largest n for literal Boolean-cube enumeration")
    args=ap.parse_args()
    if not 3 <= args.max_n <= 16:
        ap.error("choose max-n between 3 and 16")
    check_three()
    for n in range(4,args.max_n+1):
        for lam in (F(1,3),F(1),F(2),F(40)):
            b,c,x,zeta=weighted_parameters(n,lam)
            aux,tab=weighted_table(n,lam,b,c,x)
            identity_checks(n,lam,aux,tab)
            weighted_stationarity(n,lam,b,c,x,zeta)
            probs,reg,grand=stationary_equilibrium_check(n,lam,b,c,x,zeta,tab)
            if lam==40 and n==4:
                assert grand_weight(n,lam)>F(9,10)
            print(f"n={n}, lambda={lam}: sharp grand fraction {grand_weight(n,lam)} PASS")
            print(f"   stationary product at the approximate root: A quit probability "
                  f"1 - {float(1-probs[0]):.3e}, B quit probability {float(probs[-1]):.6f}, "
                  f"exact regret {float(reg):.2e}, grand-quit probability within 1e-30 of the sharp fraction")
    print("All exact grand-coalition checks passed.")

if __name__=="__main__":
    main()

