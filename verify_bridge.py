#!/usr/bin/env python3
"""Exact symbolic checks for the order-five analytic bridge; no external theorem is reproved."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
from time import perf_counter
import json

start=perf_counter()
zero=(F(0),)*5
def add(*vectors):return tuple(sum(v[i] for v in vectors) for i in range(5))
def scale(a,v):return tuple(F(a)*x for x in v)
def eq(a,b):
    if a!=b:raise AssertionError((a,b))
one,c2,c3,c4,c5=[tuple(F(i==j) for i in range(5)) for j in range(5)]
P=add(c2,c3,c4,c5)
q=[P,add(c3,c4,c5),add(c4,c5),c5]
beta=[P,scale(F(1,6),add(scale(7,P),scale(-1,c2))),
      scale(F(1,12),add(scale(17,P),scale(-5,c2),scale(-1,c3))),
      scale(F(1,8),add(scale(15,P),scale(-7,c2),scale(-3,c3),scale(-1,c4)))]
# Reconstruct the Bernstein basis at u=2s, comparing all symbolic coefficients.
rebuilt=[zero for _ in range(4)]
for j in range(4):
    for k in range(4-j):
        power=j+k
        rebuilt[power]=add(rebuilt[power],scale(comb(3,j)*comb(3-j,k)*(-1)**k*2**power,beta[j]))
for a,b in zip(q,rebuilt):eq(a,b)
# Reconstruct the full chord gap from s(1-s)Q(s).
gap=[zero for _ in range(6)];gap[1]=P
for k,c in enumerate([c2,c3,c4,c5],2):gap[k]=scale(-1,c)
factored=[zero for _ in range(6)]
for k,c in enumerate(q):
    factored[k+1]=add(factored[k+1],c)
    factored[k+2]=add(factored[k+2],scale(-1,c))
for a,b in zip(gap,factored):eq(a,b)
# Positive-slack decompositions prove the four beta inequalities once their
# analytic/external hypotheses hold. m is supplied by the midpoint certificate.
m=add(scale(15,P),scale(-7,c2),scale(-3,c3),scale(-1,c4))
h=add(c4,scale(F(3,2),add(c2,c3)))
k=add(c3,scale(F(1,3),c2))
eq(beta[0],add(scale(F(1,3),c2),scale(F(1,15),add(m,h)),scale(F(1,10),k)))
eq(beta[1],add(scale(F(2,9),c2),scale(F(7,90),add(m,h)),scale(F(7,60),k)))
eq(beta[2],add(scale(F(1,12),c2),scale(F(17,180),add(m,h)),scale(F(7,120),k)))
eq(beta[3],scale(F(1,8),m))
# Coefficients of (1+z)^5 p(1/(1+z)).  The z^2 and z terms
# equal (2!/5^2)sigma_3 and (1!/5)sigma_4, respectively.
coeffs=[scale(F(24,625),one),zero,c2,c3,c4,c5]
zcoeff=[]
for j in range(6):
    zcoeff.append(add(*(scale(comb(5-i,j),v) for i,v in enumerate(coeffs) if j<=5-i)))
sigma3=scale(F(25,2),zcoeff[2]);sigma4=scale(5,zcoeff[1])
eq(sigma3,add(scale(F(24,5),one),scale(F(75,2),c2),scale(F(25,2),c3)))
eq(sigma4,add(scale(F(24,25),one),scale(15,c2),scale(10,c3),scale(5,c4)))
eq(add(sigma4,scale(F(-1,5),sigma3)),scale(5,h))
result={'all_exact':True,'verified':True,'bernstein_coefficients_reconstructed':4,
        'chord_factorization_coefficients':6,'positive_slack_decompositions':4,
        'HD_normalization_identities':3,'elapsed_seconds':perf_counter()-start,
        'scope':'Symbolic identities and nonnegative rational linear implications only. Midpoint positivity, elementary probability lemma and published HD(5,4) are stated/proved or cited in PROOF.md.',
        'dependencies':'Python standard library only','hash_checks_performed':False}
print(json.dumps(result,indent=2))
