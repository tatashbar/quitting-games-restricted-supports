#!/usr/bin/env python3
"""Exact algebra controls for the four-player two-calendar appendix."""
from fractions import Fraction as Q
from itertools import combinations
from regret_scheme import mass

A=((0,3,-1,-15),(13,0,-14,-13),(-14,11,0,-5),(-5,-3,15,0))
def mv(p):
    return tuple(sum(a*x for a,x in zip(row,p)) for row in A)
def solve(M,b):
    n=len(b)
    B=[list(map(Q,row))+[Q(v)] for row,v in zip(M,b)]
    det=Q(1)
    for j in range(n):
        h=next((i for i in range(j,n) if B[i][j]),None)
        if h is None: return Q(0),None
        if h!=j: B[h],B[j]=B[j],B[h]; det=-det
        z=B[j][j]
        det*=z
        B[j]=[v/z for v in B[j]]
        for i in range(n):
            if i==j: continue
            z=B[i][j]
            B[i]=[a-z*c for a,c in zip(B[i],B[j])]
    return det,tuple(row[-1] for row in B)

d,x=solve(A,[1]*4)
assert d==3196 and x==tuple(Q(y,188) for y in (179,259,124,31))
proper=[]
for k in range(1,4):
    for I in combinations(range(4),k):
        d,x=solve([[A[i][j] for j in I] for i in I],[1]*k)
        if x is not None and min(x)>0:
            p=tuple(x[I.index(i)] if i in I else 0 for i in range(4))
            assert min(mv(p))<1
            proper.append(tuple(i+1 for i in I))
assert proper==[(1,2),(1,2,3)]
assert mv((Q(453,625),1,Q(276,625),Q(533,3125)))==(0,Q(3196,3125),0,0)

def disjoint(b,d):
    a=(11*b-5*d)/(14+11*b-5*d)
    c=(3*b-15*d)/(1+3*b-15*d)
    return a,c,-5*a+15*c-3*b/(1-b),13*a-14*c-13*d/(1-d)
assert disjoint(Q(4,25),Q(33,1250))[2]>Q(7,100)
assert disjoint(Q(1,10),Q(171,10000))[2]<-Q(4,100)
assert min(disjoint(Q(1,10),Q(21,1250))[2:])>Q(1,100)
assert disjoint(Q(4,25),Q(84,3125))[2]<-Q(2,100)
assert disjoint(Q(4,25),Q(84,3125))[3]<-Q(5,1000)
assert (15*Q(9,10)**2+12)/(225/Q(145,100)**2-Q(350,196))<Q(23,100)
assert -Q(511,100)+Q(23,100)*Q(187,10)<0

def triple_d(c):
    return c*Q(445,1404)/((1-Q(14,13)*c)*(1-c/3))
def triple_diff(c):
    d=triple_d(c)
    return d/c-Q(28,65)*(1-d)*(1-5*d)
c0,c1=Q(8,100),Q(9,100)
assert 0<triple_d(c0)<triple_d(c1)<Q(1,5)
assert triple_diff(c0)<0<triple_diff(c1)
for c in (c0,c1):
    d=triple_d(c)
    P=(Q(14,13)*c,c/3,c,Q(0))
    R=(d,5*d,Q(0),d)
    assert mv(P)==(0,0,-Q(445,39)*c,Q(112,13)*c)
    assert mv(R)==(0,0,36*d,-20*d)
    assert mass(P,7)>0 and mass(R,11)>0
print("PASS exact principal systems, disjoint-pair brackets and triple-cycle brackets")
