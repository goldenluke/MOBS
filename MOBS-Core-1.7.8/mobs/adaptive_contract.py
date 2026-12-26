"""Finite conditional experiment trees; solver-free structural contract."""
from fractions import Fraction as Q
from .protocol import need
MAX_NODES=2000
MAX_DEPTH=6
MAX_STATES=30
MAX_SCHEDULES=128
MAX_FIXED_NODES=20000

def rat(x):
    need(isinstance(x,(str,int,Q)) and not isinstance(x,bool),'expected rational');need(not isinstance(x,str) or len(x)<=4096,'rational too large')
    q=Q(x);need(max(q.numerator.bit_length(),q.denominator.bit_length())<=16384,'rational too large');return q

def contract(tree,g,s,budget,gamma):
    g=list(map(rat,g));s=[Q(1)]*len(g) if s is None else list(map(rat,s));budget=rat(budget);gamma=rat(gamma)
    need(0<len(g)<=MAX_STATES and len(g)==len(s) and min(s)>0 and budget>=0 and gamma>=0,'adaptive parameters')
    n=len(g);count=0
    def parse(t,depth):
        nonlocal count
        count+=1;need(count<=MAX_NODES and depth<=MAX_DEPTH,'tree size/depth limit')
        need(isinstance(t,dict) and set(t)<={'actions','stop'} and isinstance(t.get('actions',{}),dict),'node format')
        stop=t.get('stop',True);need(type(stop)is bool,'stop flag');actions={}
        for name,a in sorted(t.get('actions',{}).items()):
            need(isinstance(name,str) and 0<len(name)<=128 and isinstance(a,dict) and set(a)=={'cost','outcomes'},'action format')
            c=rat(a['cost']);need(c>=0 and isinstance(a['outcomes'],list) and bool(a['outcomes']),'action cost/outcomes')
            outs=[]
            for o in a['outcomes']:
                need(isinstance(o,dict) and set(o)=={'p','next'},'outcome format');p=list(map(rat,o['p']));need(len(p)==n and min(p)>=0,'conditional kernel');outs.append({'p':p,'next':parse(o['next'],depth+1)})
            need(all(sum(o['p'][i] for o in outs)==1 for i in range(n)),'conditional probabilities must sum to 1')
            actions[name]={'cost':c,'outcomes':outs}
        need(stop or bool(actions),'empty forced node');return {'stop':stop,'actions':actions}
    parsed=parse(tree,0)
    def prune(t,b):
        actions={}
        for name,a in t['actions'].items():
            if a['cost']>b:continue
            children=[prune(o['next'],b-a['cost']) for o in a['outcomes']]
            if any(c is None for c in children):continue
            actions[name]={'cost':a['cost'],'outcomes':[{'p':o['p'],'next':c} for o,c in zip(a['outcomes'],children)]}
        if not t['stop'] and not actions:return None
        return {'stop':t['stop'],'actions':actions}
    pruned=prune(parsed,budget);need(pruned is not None,'no pathwise-feasible policy')
    return parsed,pruned,g,s,budget,gamma

def flatten(tree,n,limit=MAX_NODES):
    nodes=[]
    def walk(t,likelihood,parent=None):
        j=len(nodes);need(j<limit,'expanded node limit');nodes.append(None);acts={}
        for name,a in t['actions'].items():
            children=[walk(o['next'],[x*y for x,y in zip(likelihood,o['p'])],(j,name)) for o in a['outcomes']]
            acts[name]=(a['cost'],children)
        nodes[j]={'stop':t['stop'],'actions':acts,'likelihood':likelihood,'parent':parent};return j
    walk(tree,[Q(1)]*n);return nodes

def fixed_schedules(tree):
    """Common legal schedules, including empty, on all structural branches."""
    schedules=[]
    def visit(frontier,seq):
        if all(t['stop'] for t in frontier):
            schedules.append(seq);need(len(schedules)<=MAX_SCHEDULES,'fixed schedule limit')
        for a in sorted(set.intersection(*(set(t['actions']) for t in frontier))):
            nxt=[o['next'] for t in frontier for o in t['actions'][a]['outcomes']];visit(nxt,seq+[a])
    visit([tree],[]);return schedules

def fixed_tree(tree,schedules,n):
    """Random choice of an entire schedule before observing; terminal action remains history-dependent."""
    def restrict(t,seq):
        if not seq:return {'stop':True,'actions':{}}
        name=seq[0];a=t['actions'][name]
        return {'stop':False,'actions':{name:{'cost':a['cost'],'outcomes':[{'p':o['p'],'next':restrict(o['next'],seq[1:])} for o in a['outcomes']]}}}
    need(bool(schedules),'no common legal schedule');return {'stop':False,'actions':{f's{j:04}':{'cost':0,'outcomes':[{'p':[1]*n,'next':restrict(tree,seq)}]} for j,seq in enumerate(schedules)}}
