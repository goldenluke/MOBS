"""Exact profiles for weighted hypergraph density with a small supplied cover."""
from fractions import Fraction as Q
from .cover_contract import contract
from .verify_cover_profile import summarize

def configurations(n,E,C,V):
    pos={v:j for j,v in enumerate(C)};outside=[i for i in range(n) if i not in pos]
    edges=[]
    for T,w in E:
        mask=sum(1<<pos[i] for i in T if i in pos);j=next((i for i in T if i not in pos),None);edges.append((mask,j,w))
    for mask in range(1<<len(C)):
        S=tuple(v for j,v in enumerate(C) if mask>>j&1);base=0;gain={i:0 for i in outside}
        for required,j,w in edges:
            if required&mask==required:
                if j is None:base+=w
                else:gain[j]+=w
        yield S,base,sum(V[i] for i in S),gain

def density_profile(n,edges,cover,vertex_weights=None):
    E,C,W,I,V,scale=contract(n,edges,cover,vertex_weights);config=list(configurations(n,I,C,V));ans=[]
    if len(set(V))==1:
        best=[None]*(n+1)
        for S,c,v,G in config:
            order=sorted(G,key=lambda i:(-G[i],i));t=len(S)
            for j in range(len(order)+1):
                k=t+j
                if k:
                    value=Q(c,k*V[0])
                    if best[k] is None or value>best[k][0]:best[k]=(value,S,order,j)
                if j<len(order):c+=G[order[j]]
        b=(Q(0),(),[0],1)
        for k in range(1,n+1):
            if best[k][0]>=b[0]:b=best[k]
            selected=set(b[1])|set(b[2][:b[3]])
            ans.append(dict(order=k,value=b[0]*scale,witness=[i for i in range(n) if i in selected]))
    else:
        # For a threshold z, maximize C(S)-z W(S) over nonempty |S|<=k.
        def oracle(k,z):
            best=None
            for S,c,v,G in config:
                if len(S)>k:continue
                score=c-z*v;order=sorted(G,key=lambda i:(-(G[i]-z*V[i]),i))[:k-len(S)]
                if S and (best is None or score>best[0]):best=(score,S,order,0)
                for j,i in enumerate(order,1):
                    score+=G[i]-z*V[i]
                    if best is None or score>best[0]:best=(score,S,order,j)
            score,S,order,j=best
            return score,S+tuple(order[:j])
        high=Q(1+sum(w for _,w in I));sep=Q(1,sum(V)**2);low=Q(0);J=(0,)
        for k in range(1,n+1):
            l=low;u=high
            while u-l>=sep:
                z=(l+u)/2;score,S=oracle(k,z)
                if score>=0:l=z;J=S
                else:u=z
            S=set(J);low=Q(sum(w for T,w in I if set(T)<=S),sum(V[i] for i in S));ans.append(dict(order=k,value=low*scale,witness=sorted(S)))
    o=dict(kind='cover_density_profile',n=n,edges=E,cover=C,vertex_weights=W,levels=ans);o['summary']=summarize(o);return o
