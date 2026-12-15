"""Analytic and interval controls for the discounted infinite-horizon extension."""
from fractions import Fraction as Q
from .infinite import infinite

def blind(P,c=0):return {'a':{'cost':c,'outcomes':{'*':P}}}
def reveal_after(P,c=0):return {'a':{'cost':c,'outcomes':{str(o):[[p if j==o else 0 for j,p in enumerate(row)] for row in P] for o in range(len(P))}}}
def reveal_before(P,c=0):return {'a':{'cost':c,'outcomes':{str(o):[row if i==o else [0]*len(P) for i,row in enumerate(P)] for o in range(len(P))}}}
def memory(n=2):
    mem=[dict(action='a',estimate=i, next={str(j):j for j in range(n)}) for i in range(n)]
    return [dict(initial=i,memory=mem) for i in range(n)]
def jobs():
    j={};I=[[1,0],[0,1]];P=[[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)]];R=[[Q(1,2)]*2 for _ in range(2)]
    for H in [1,2,4,8,16]:j[f'infinite/blind-static-{H}']=infinite(blind(I),[0,1],horizon=H,discount='3/4')
    j['infinite/iid-reset']=infinite(blind(R),[0,1],horizon=1,discount='3/4')
    j['infinite/reveal-after']=infinite(reveal_after(P),[0,1],horizon=1,discount='3/4',controllers=memory())
    j['infinite/reveal-before']=infinite(reveal_before(P),[0,1],horizon=1,discount='3/4',controllers=memory())
    j['infinite/zero-discount']=infinite(blind(I),[0,1],horizon=1,discount=0)
    j['infinite/constant-target-cost']=infinite(blind(P,'1/3'),[2,2],horizon=2,discount='3/4',gamma='1/2')
    A=blind(P);A['reveal']=reveal_after(P,'1/4')['a'];mem=[dict(action='reveal',estimate=i,next={'0':0,'1':1}) for i in range(2)]
    j['infinite/action-choice']=infinite(A,[0,1],horizon=3,discount='1/2',gamma='1/2',controllers=[dict(initial=i,memory=mem) for i in range(2)])
    j['infinite/heterogeneous']=infinite(blind(R),[0,3],[2,5],initial=[[Q(2,3),Q(1,3)],[Q(1,3),Q(2,3)]],horizon=2,discount='1/2')
    return j
