#!/usr/bin/env python3
"""Independent checks of results.json (no shared code with census.c)."""
import json, math
from collections import Counter
R=json.load(open('results.json')); X=R['X']
def primes_upto(n):
    c=bytearray(b'\x01')*(n+1); c[0:2]=b'\x00\x00'
    for i in range(2,int(n**.5)+1):
        if c[i]: c[i*i::i]=b'\x00'*len(c[i*i::i])
    return [i for i in range(n+1) if c[i]]
PR=primes_upto(2_000_000)
def is_squarefree(n):
    for p in PR:
        if p*p>n: break
        if n%(p*p)==0: return False
    return True
def check_gap(s,g):
    return is_squarefree(s) and is_squarefree(s+g) and all(not is_squarefree(s+i) for i in range(1,g))
# 1. brute hist to 10^7 vs stored snapshot-independent recomputation
N=10**7; sf=bytearray(b'\x01')*(N+1)
for p in PR:
    q=p*p
    if q>N: break
    sf[q::q]=b'\x00'*len(sf[q::q])
prev=None; hist=Counter(); cnt=0
for n in range(1,N+1):
    if sf[n]:
        cnt+=1
        if prev is not None: hist[n-prev]+=1
        prev=n
assert cnt==6079291, cnt
assert max(hist)==10
print('brute 1e7 Q',cnt,'hist',dict(sorted(hist.items())))
# 2. Q(X) via Moebius summatory Q(x)=sum_i mu(i) floor(x/i^2)
def Q_mobius(x):
    m=int(x**.5); mu=[1]*(m+1); primes=[]; comp=[False]*(m+1)
    for i in range(2,m+1):
        if not comp[i]: primes.append(i); mu[i]=-1
        for p in primes:
            if i*p>m: break
            comp[i*p]=True
            if i%p==0: mu[i*p]=0; break
            mu[i*p]=-mu[i]
    return sum(mu[i]*(x//(i*i)) for i in range(1,m+1) if mu[i])
for k,v in R['snapshots'].items():
    q=Q_mobius(int(k)); assert q==v['Q'],(k,q,v['Q']); print('Q_mobius',k,q,'OK')
# 3. consistency of main hist
h={int(g):c for g,c in R['hist'].items()}
assert sum(h.values())==R['Q']-1
assert sum(g*c for g,c in h.items())==R['last']-1
assert max(h)==R['maxgap']
# 4. every big gap and exceedance verified by trial division; ratio margin
C=math.pi**2/6; minmargin=9
for e in R['big_gaps']:
    assert check_gap(e['s'],e['g']), e
for e in R['exceedances']:
    assert check_gap(e['s'],e['g']), e
    r=e['g']*math.log(math.log(e['s']))/math.log(e['s'])
    assert r>C and abs(r-e['ratio'])<1e-12
    minmargin=min(minmargin,r-C)
print('big gaps checked',len(R['big_gaps']),'exceedances checked',len(R['exceedances']),'min ratio margin',minmargin)
assert minmargin>1e-6
# 5. negative controls: mutated claims must be rejected
assert not check_gap(R['big_gaps'][0]['s'],R['big_gaps'][0]['g']+1)
assert not check_gap(221167421,13)   # true gap there is 12
assert not is_squarefree(4*1234567)
fake=dict(s=2*10**12,g=13); r=fake['g']*math.log(math.log(fake['s']))/math.log(fake['s'])
assert r<C  # a gap-13 at 2e12 would NOT be an exceedance
print('negative controls OK')
print('PASS')
