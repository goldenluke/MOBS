"""Abstract rational kernel families, with disjoint parameter grids."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict

MODULES = (
    'product', 'mixture', 'collision', 'erasure', 'permutation',
    'asymmetric', 'projection', 'convolution', 'rational-grid', 'heterogeneous-scale',
)

def scenario(module,j,split):
    if module not in MODULES or split not in ('development','test') or not 0<=j<4:
        raise ValueError('unknown scenario or grid index')
    t=2*j+int(split=='test'); g=Q(t,7); s=Q(1); d=defaultdict(Q)
    def add(c,a,p):
        if p:d[c,a]+=p
    if module=='product':
        p=Q(t+1,9);q=Q(8-t,9)
        for c,a in product(range(2),repeat=2):add(c,a,(p if c else 1-p)*(q if a else 1-q))
    elif module=='mixture':
        p=Q(t+1,9);add(0,1,p);add(1,0,(1-p)/2);add(2,2,(1-p)/2)
    elif module=='collision':
        add(t%2,t//2,Q(1))
    elif module=='erasure':
        p=Q(t+1,16);add(t%4,t//2,1-p);add(0,0,p)
    elif module=='permutation':
        for h in range(4):add(h,(h+t)%4,Q(1+int(h==t%4),5))
    elif module=='asymmetric':
        p=Q(t+1,10);q=Q(1+t%3,8);add(0,t%4,p);add(1,(t+1)%4,(1-p)*q);add(2,(t+2)%4,(1-p)*(1-q))
    elif module=='projection':
        add(t//2,t%2,Q(3,4));add(t//2,(t+1)%2,Q(1,4))
    elif module=='convolution':
        for h in range(4):add((t+h)%4,(t+2*h)%4,Q(h+1,10))
    elif module in ('rational-grid','heterogeneous-scale'):
        weights=[1+((t+1)*(i+3)+i*i)%11 for i in range(16)];total=sum(weights)
        for i,w in enumerate(weights):add(i//4,i%4,Q(w,total))
        if module=='heterogeneous-scale':s=Q(t+2,4)
    if sum(d.values())!=1 or any(p<0 for p in d.values()):raise ValueError('invalid abstract kernel')
    return dict(id=f'{module}-{split}-{j}',g=g,s=s,joint=d)

def kernel(scenarios,rep):
    if rep not in ('coarse','auxiliary','joint'):raise ValueError('unknown representation')
    K=[]
    for sc in scenarios:
        row=[Q(0)]*(16 if rep=='joint' else 4)
        for (c,a),p in sc['joint'].items():row[4*c+a if rep=='joint' else c if rep=='coarse' else a]+=p
        K.append(row)
    return K
