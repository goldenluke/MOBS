"""Finite controlled hidden-state process, exact rational joint transition/observation kernels."""
from fractions import Fraction as Q
from .adaptive_contract import rat, fixed_schedules, MAX_FIXED_NODES
from .protocol import need
MAX_STATES=12
MAX_SCENARIOS=30
MAX_NODES=2000
MAX_DEPTH=6
MAX_CELLS=200000

def contract(tree,g,s,initial,budget,gamma):
    g=list(map(rat,g));n=len(g);s=[Q(1)]*n if s is None else list(map(rat,s));b=rat(budget);gamma=rat(gamma)
    need(0<n<=MAX_STATES and len(s)==n and min(s)>0 and b>=0 and gamma>=0,'dynamic parameters')
    def matrix(x):
        need(isinstance(x,list) and all(isinstance(row,list) and len(row)==n for row in x),'matrix dimensions')
        X=[list(map(rat,row)) for row in x];need(all(min(row)>=0 for row in X),'negative probability');return X
    I=matrix(initial) if initial is not None else [[Q(int(i==j)) for j in range(n)] for i in range(n)]
    need(0<len(I)<=MAX_SCENARIOS and all(sum(row)==1 for row in I),'initial scenario distributions')
    nodes=cells=0
    def parse(t,depth):
        nonlocal nodes,cells
        nodes+=1;need(nodes<=MAX_NODES and depth<=MAX_DEPTH,'dynamic tree size/depth limit')
        need(isinstance(t,dict) and set(t)<={'stop','actions'} and isinstance(t.get('actions',{}),dict),'dynamic node format')
        stop=t.get('stop',True);need(type(stop)is bool,'stop flag');actions={}
        need(all(isinstance(a,str) and 0<len(a)<=128 for a in t.get('actions',{})),'action names')
        for name,a in sorted(t.get('actions',{}).items()):
            need(isinstance(a,dict) and set(a)=={'cost','outcomes'},'dynamic action format');c=rat(a['cost']);need(c>=0 and isinstance(a['outcomes'],list) and bool(a['outcomes']),'cost/outcomes');outs=[]
            for o in a['outcomes']:
                need(isinstance(o,dict) and set(o)=={'M','next'},'outcome fields');M=matrix(o['M']);need(len(M)==n,'transition dimensions');cells+=n*n;need(cells<=MAX_CELLS,'dynamic matrix cell limit');outs.append({'M':M,'next':parse(o['next'],depth+1)})
            need(all(sum(sum(o['M'][i]) for o in outs)==1 for i in range(n)),'joint transition/observation normalization');actions[name]={'cost':c,'outcomes':outs}
        need(stop or bool(actions),'empty forced node');return {'stop':stop,'actions':actions}
    raw=parse(tree,0)
    def prune(t,left):
        actions={}
        for name,a in t['actions'].items():
            if a['cost']>left:continue
            ch=[prune(o['next'],left-a['cost']) for o in a['outcomes']]
            if any(x is None for x in ch):continue
            actions[name]={'cost':a['cost'],'outcomes':[{'M':o['M'],'next':x} for o,x in zip(a['outcomes'],ch)]}
        return {'stop':t['stop'],'actions':actions} if t['stop'] or actions else None
    return raw,prune(raw,b),g,s,I,b,gamma

def fixed_tree(tree,seqs,n):
    def restrict(t,seq):
        if not seq:return {'stop':True,'actions':{}}
        a=t['actions'][seq[0]];return {'stop':False,'actions':{seq[0]:{'cost':a['cost'],'outcomes':[{'M':o['M'],'next':restrict(o['next'],seq[1:])} for o in a['outcomes']]}}}
    # Bound expansion before allocating copies.
    def count(t,seq):
        return 1 if not seq else 1+sum(count(o['next'],seq[1:]) for o in t['actions'][seq[0]]['outcomes'])
    need(bool(seqs) and 1+sum(count(tree,q) for q in seqs)<=MAX_FIXED_NODES,'fixed expansion limit')
    eye=[[Q(int(i==j)) for j in range(n)] for i in range(n)]
    return {'stop':False,'actions':{f's{j:04}':{'cost':Q(0),'outcomes':[{'M':eye,'next':restrict(tree,seq)}]} for j,seq in enumerate(seqs)}}

def structure(tree,limit=MAX_FIXED_NODES):
    nodes=[]
    def walk(t,parent=None):
        j=len(nodes);need(j<limit,'expanded node limit');nodes.append(None);actions={}
        for name,a in t['actions'].items():
            actions[name]=(a['cost'],[(o['M'],walk(o['next'],(j,name))) for o in a['outcomes']])
        nodes[j]={'stop':t['stop'],'actions':actions,'parent':parent};return j
    walk(tree);return nodes

def lift_static(tree,n):
    """Identity transition embedding for the 1.6.0 conditional tree format."""
    return {'stop':tree.get('stop',True),'actions':{a:{'cost':v['cost'],'outcomes':[{'M':[[rat(o['p'][i]) if i==j else Q(0) for j in range(n)] for i in range(n)],'next':lift_static(o['next'],n)} for o in v['outcomes']]} for a,v in tree.get('actions',{}).items()}}
