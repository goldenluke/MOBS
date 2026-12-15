"""Rational controls for time-varying hidden states."""
from fractions import Fraction as Q
from .dynamic import dynamic
from .dynamic_contract import lift_static
from .adaptive_benchmark import branch_tree,dependent_tree

def leaf():return {'stop':True}
def node(name,matrices,children=None,cost=1,stop=False):
    return {'stop':stop,'actions':{name:{'cost':cost,'outcomes':[{'M':M,'next':t} for M,t in zip(matrices,children if children is not None else [leaf() for _ in matrices])]}}}
def reveal_before(e):
    e=Q(e);return node('observe-and-transition',[[[1-e,e],[0,0]],[[0,0],[e,1-e]]])
def reveal_after(e):
    e=Q(e);return node('transition-and-observe',[[[1-e,0],[e,0]],[[0,e],[0,1-e]]])
def wait(e,stop=False):
    e=Q(e);return node('wait',[[[1-e,e],[e,1-e]]],stop=stop)
def observe_then_reset(stop=False):
    return node('reveal',[[[1,0],[0,0]],[[0,0],[0,1]]],[wait(Q(1,2),stop=stop),wait(Q(1,2),stop=stop)])
def moving_context():
    def walk(t,depth):
        return {'stop':t.get('stop',True),'actions':{a:{'cost':v['cost'],'outcomes':[{'M':[[o['p'][i^(depth%2)] if j==i^1 else 0 for j in range(4)] for i in range(4)],'next':walk(o['next'],depth+1)} for o in v['outcomes']]} for a,v in t.get('actions',{}).items()}}
    return walk(branch_tree(),0)
def no_common():
    return node('probe',[[[0,1],[0,0]],[[0,0],[1,0]]],[node('A',[[[1,0],[0,1]]]),node('B',[[[1,0],[0,1]]])],cost=0)
def jobs():
    J={}
    def add(name,tree,g=[0,1],**kwargs):J['dynamic/'+name]=dynamic(tree,g,compare_open_loop=True,**kwargs)
    for e in (Q(0),Q(1,4),Q(1,2)):
        add('observe-before-'+str(e),reveal_before(e),budget=1)
        add('observe-after-'+str(e),reveal_after(e),budget=1)
    add('forced-reset',observe_then_reset(),budget=2)
    add('optional-reset',observe_then_reset(True),budget=2)
    add('known-initial-forced-drift',wait(Q(1,4)),initial=[[1,0]],budget=1)
    add('known-initial-stop',wait(Q(1,4),True),initial=[[1,0]],budget=1)
    add('moving-context',moving_context(),[0,1,0,1],budget=2)
    add('moving-context-penalized',moving_context(),[0,1,0,1],budget=2,gamma=Q(1,16))
    add('static-embedding',lift_static(dependent_tree(),2),[0,3],s=[2,5],budget=2,gamma=Q(1,20))
    add('controlled-reset',{'stop':True,'actions':{'reset':{'cost':1,'outcomes':[{'M':[[1,0],[1,0]],'next':leaf()}]}}},budget=1,gamma=Q(1,8))
    add('initial-mixture',leaf(),initial=[[Q(3,4),Q(1,4)],[Q(2,3),Q(1,3)]],budget=0)
    add('over-budget',wait(Q(1,4)),budget=0)
    add('no-common-schedule',no_common(),budget=1)
    return J
