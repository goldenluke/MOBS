"""Finite-state homogeneous controlled kernels and deterministic finite-memory tails."""
from fractions import Fraction as Q
from .adaptive_contract import rat
from .protocol import need

def contract(actions,g,s,initial,discount,gamma,horizon,controllers):
    g=list(map(rat,g)); n=len(g); s=[Q(1)]*n if s is None else list(map(rat,s)); b=rat(discount); gamma=rat(gamma)
    need(0<n<=8 and len(s)==n and min(s)>0 and 0<=b<1 and gamma>=0,'infinite parameters')
    need(type(horizon) is int and 1<=horizon<=24,'prefix horizon')
    def matrix(M):
        need(isinstance(M,list) and len(M)==n and all(isinstance(r,list) and len(r)==n for r in M),'matrix shape')
        M=[list(map(rat,r)) for r in M];need(all(min(r)>=0 for r in M),'negative transition');return M
    I=[[Q(int(i==j)) for j in range(n)] for i in range(n)] if initial is None else [list(map(rat,r)) for r in initial]
    need(0<len(I)<=30 and all(len(r)==n and min(r)>=0 and sum(r)==1 for r in I),'initial distributions')
    need(isinstance(actions,dict) and 0<len(actions)<=8 and all(isinstance(a,str) and 0<len(a)<=128 for a in actions),'actions')
    A={}
    for a,spec in sorted(actions.items()):
        need(isinstance(spec,dict) and set(spec)=={'cost','outcomes'},'action fields')
        c=rat(spec['cost']); O=spec['outcomes'];need(c>=0 and isinstance(O,dict) and 0<len(O)<=8 and all(isinstance(o,str) and 0<len(o)<=128 for o in O),'action outcomes')
        O={o:matrix(M) for o,M in sorted(O.items())};need(all(sum(sum(M[i]) for M in O.values())==1 for i in range(n)),'kernel normalization');A[a]={'cost':c,'outcomes':O}
    branching=sum(len(a['outcomes']) for a in A.values());need(sum(branching**d for d in range(horizon+1))<=3000,'prefix tree limit')
    targets=sorted(set(g)); C=[]
    # All constant tails are always included. Other tails are supplied as finite automata.
    for a in A:
        for d in targets:C.append({'initial':0,'memory':[{'action':a,'estimate':d,'next':{o:0 for o in A[a]['outcomes']}}]})
    if controllers is None:controllers=[]
    need(isinstance(controllers,list) and len(controllers)<=32,'controller limit');custom=[]
    for T in controllers:
        need(isinstance(T,dict) and set(T)=={'initial','memory'},'controller fields');mem=T['memory'];j=T['initial'];need(isinstance(mem,list) and 0<len(mem)<=8 and len(mem)*n<=48 and type(j)is int and 0<=j<len(mem),'controller memory');out=[]
        for z in mem:
            need(isinstance(z,dict) and set(z)=={'action','estimate','next'} and z['action'] in A,'controller node');a=z['action'];d=rat(z['estimate']);nxt=z['next'];need(d in targets and isinstance(nxt,dict) and set(nxt)==set(A[a]['outcomes']) and all(type(k)is int and 0<=k<len(mem) for k in nxt.values()),'controller next/estimate');out.append({'action':a,'estimate':d,'next':nxt})
        custom.append({'initial':j,'memory':out})
    C+=custom
    return A,g,s,I,b,gamma,horizon,custom,C

def tree(A,H):
    nodes=[]
    def build(t,parent):
        j=len(nodes);nodes.append({'depth':t,'parent':parent,'children':{}})
        if t<H:
            for a,v in A.items():nodes[j]['children'][a]={o:build(t+1,(j,a)) for o in v['outcomes']}
        return j
    build(0,None);return nodes

def multiply(w,M):return [sum(w[i]*M[i][j] for i in range(len(w))) for j in range(len(w))]

def dot(a,b):return sum(x*y for x,y in zip(a,b))

def losses(g,s,d):return [abs(d-x)/v for x,v in zip(g,s)]
