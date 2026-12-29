#!/usr/bin/env python3
import json, math, os, sys
from collections import Counter
d=sys.argv[1]; B=int(sys.argv[2]); X=int(sys.argv[3])
blocks=[]
for fn in sorted(os.listdir(d)):
    if not fn.startswith('block-') or not fn.endswith('.txt'): continue
    lines=open(os.path.join(d,fn)).read().splitlines()
    t=lines[0].split(); kv=dict(zip(t[::2],t[1::2]))
    hist=Counter()
    for tok in lines[1].split()[1:]:
        g,c=tok.split(':'); hist[int(g)]+=int(c)
    i=2; big=[]; exc=[]
    for name,lst in (('big',big),('exc',exc)):
        n=int(lines[i].split()[1]); i+=1
        for _ in range(n):
            s,g=lines[i].split(); lst.append((int(s),int(g))); i+=1
    blocks.append(dict(b=int(kv['block']),lo=int(kv['lo']),hi=int(kv['hi']),count=int(kv['count']),
        first=int(kv['first']),last=int(kv['last']),hist=hist,big=big,exc=exc))
blocks.sort(key=lambda z:z['b'])
assert [z['b'] for z in blocks]==list(range(len(blocks))), "missing blocks"
assert blocks[0]['lo']==1 and blocks[-1]['hi']==X
for a,b in zip(blocks,blocks[1:]): assert b['lo']==a['hi']+1
def snapshot(upto):
    bs=[z for z in blocks if z['hi']<=upto]
    assert bs and bs[-1]['hi']==upto
    hist=Counter(); count=0; big=[]; exc=[]; prev=None
    for z in bs:
        hist.update(z['hist']); count+=z['count']; big+=z['big']; exc+=z['exc']
        if prev is not None:
            g=z['first']-prev; hist[g]+=1
            if g>=12: big.append((prev,g))
            if g>=8 and prev>16 and g*math.log(math.log(prev))/math.log(prev)>math.pi**2/6: exc.append((prev,g))
        prev=z['last']
    big.sort(); exc.sort()
    return dict(X=upto,Q=count,first=bs[0]['first'],last=prev,
        hist={str(g):hist[g] for g in sorted(hist)},maxgap=max(hist),
        nbig=len(big),nexc=len(exc),big=big,exc=exc)
snaps={}
for upto in [10**9,10**10,10**11,10**12,X]:
    if upto<=X and upto%B==0: snaps[str(upto)]=snapshot(upto)
main=snaps[str(X)]
# consistency
hist={int(g):c for g,c in main['hist'].items()}
assert sum(hist.values())==main['Q']-1
assert sum(g*c for g,c in hist.items())==main['last']-main['first']
exc_out=[dict(s=s,g=g,ratio=g*math.log(math.log(s))/math.log(s)) for s,g in main['exc']]
out=dict(X=X,Q=main['Q'],last=main['last'],maxgap=main['maxgap'],
  hist=main['hist'],snapshots={k:{kk:vv for kk,vv in v.items() if kk not in('big','exc')} for k,v in snaps.items()},
  exceedances=exc_out,big_gaps=[dict(s=s,g=g) for s,g in main['big']])
json.dump(out,open('results.json','w'),indent=1)
with open('exceedances.csv','w') as f:
    f.write('s,gap,ratio\n')
    for e in exc_out: f.write(f"{e['s']},{e['g']},{e['ratio']:.15f}\n")
with open('big_gaps.csv','w') as f:
    f.write('s,gap\n')
    for s,g in main['big']: f.write(f"{s},{g}\n")
with open('blocks.csv','w') as f:
    f.write('block,lo,hi,count,first,last\n')
    for z in blocks: f.write(f"{z['b']},{z['lo']},{z['hi']},{z['count']},{z['first']},{z['last']}\n")
for k,v in snaps.items():
    print(k,'Q',v['Q'],'maxgap',v['maxgap'],'nexc',v['nexc'],'nbig',v['nbig'],'hist',v['hist'])
print('first gap15', [x for x in main['big'] if x[1]==15][:3])
print('max ratio exc', max(exc_out,key=lambda e:e['ratio']) if exc_out else None)
