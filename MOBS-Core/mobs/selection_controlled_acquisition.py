"""Finite controlled observations; hidden model fixed for the episode.
Conditional laws depend on the ordered (intervention, observation) history.
Exact enumeration and rational verification require no optimizer on replay.
"""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from .selection_obstruction import _q, _require, solve_game, verify_game
from .protocol import canonical


def _integer(x, lo, hi, message):
    _require(type(x) is int and lo <= x <= hi, message)
    return x


def _construct(alphabets, models, costs, *, budget, horizon, eta=1, regret=True,
               max_trees=20000, max_work=200000, max_states=10000):
    """Enumerate distinct loss vectors of feasible deterministic trees.
    Each model must specify every reachable feasible conditional transition.
    Repeated interventions are allowed, even at zero cost; horizon binds.
    """
    _integer(horizon,0,8,'invalid horizon')
    _integer(max_trees,1,100000,'invalid tree cap')
    _integer(max_work,1,1000000,'invalid work cap')
    _integer(max_states,1,100000,'invalid state cap')
    _require(type(regret) is bool,'invalid regret flag')
    c=list(map(_q,costs)); B=_q(budget); e=_q(eta); d=len(c)
    _require(0<=d<=12 and len(alphabets)==d and B>=0 and e>=0 and all(v>=0 for v in c),'invalid resources')
    for row in alphabets:
        _require(0<len(row)<=16 and all(type(v) in (str,int) for v in row) and len(set(row))==len(row),'invalid observation alphabet')
    _require(bool(models) and all(bool(row) for row in models),'empty model catalog')
    _require(sum(map(len,models))<=500,'model cap exceeded')
    ids=[]; losses=[]; laws=[]; q=None
    for i,group in enumerate(models):
        for j,m in enumerate(group):
            _require(set(m)=={'losses','transitions'},'invalid model fields')
            l=list(map(_q,m['losses'])); q=len(l) if q is None else q
            _require(0<q<=100 and len(l)==q and all(v>=0 for v in l),'invalid losses')
            baseline=min(l) if regret else Q(0)
            losses.append(tuple(v-baseline for v in l)); ids.append([i,j]); table={}
            _require(len(m['transitions'])<=max_states*d,'transition table cap')
            for r in m['transitions']:
                _require(set(r)=={'history','query','probabilities'},'invalid transition fields')
                h=[]
                for pair in r['history']:
                    _require(len(pair)==2,'invalid history event')
                    k=_integer(pair[0],0,d-1,'invalid history query')
                    _require(type(pair[1]) in (str,int) and pair[1] in alphabets[k],'invalid history observation')
                    h.append((k,pair[1]))
                _require(len(h)<horizon,'transition beyond horizon')
                k=_integer(r['query'],0,d-1,'invalid query')
                p=tuple(map(_q,r['probabilities'])); key=(tuple(h),k)
                _require(len(p)==len(alphabets[k]) and min(p)>=0 and sum(p)==1 and key not in table,'invalid or duplicate transition')
                table[key]=p
            laws.append(table)
    n=len(ids); work=0; states=0
    def charge():
        nonlocal work
        work+=1; _require(work<=max_work,'construction work cap exceeded')
    @lru_cache(None)
    def visit(h, active, remaining):
        nonlocal states
        states+=1; _require(states<=max_states,'history state cap exceeded')
        candidates={}
        def add(vec, tree):
            charge(); candidates.setdefault(vec,tree)
            _require(len(candidates)<=max_trees and len(candidates)*n<=100000,'tree or matrix cap exceeded')
        for a in range(q):
            add(tuple(losses[i][a] for i in active), {'action':a})
        if len(h)==horizon:return tuple(candidates.items())
        for k in range(d):
            if c[k]>remaining:continue
            _require(all((h,k) in laws[i] for i in active),'missing reachable conditional transition: '+str((h,k)))
            branches=[]
            for z,label in enumerate(alphabets[k]):
                nxt=tuple(i for i in active if laws[i][h,k][z]>0)
                if nxt:
                    opts=visit(h+((k,label),),nxt,remaining-c[k]); branches.append((z,label,nxt,opts))
            count=1
            for _,_,_,opts in branches:
                count*=len(opts); _require(count<=max_work-work,'construction work cap exceeded')
            loc={i:j for j,i in enumerate(active)}
            for choices in product(*(b[3] for b in branches)):
                vals=[e*c[k]]*len(active); children=[]
                for (z,label,nxt,_),(vec,tree) in zip(branches,choices):
                    children.append({'observation':label,'tree':tree})
                    for i,v in zip(nxt,vec):vals[loc[i]]+=laws[i][h,k][z]*v
                add(tuple(vals),{'query':k,'branches':children})
        return tuple(candidates.items())
    entries=visit((),tuple(range(n)),B)
    T=[t for _,t in entries]; L=[[list(v[i] for v,_ in entries)] for i in range(n)]
    return T,L,ids,work,states


def _result(T,ids,work,states,z):
    return dict(certificate=z,tree_count=len(T),model_ids=ids,construction_work=work,history_states=states,
                support=[dict(tree=t,probability=p) for t,p in zip(T,z['policy'][0]) if p>0],
                nature_support=[dict(model=i,probability=p) for i,p in zip(ids,z['prior']) if p>0],
                worst_models=[i for i,v in zip(ids,z['scenario_losses']) if v==z['upper']])


def controlled_acquisition(alphabets,models,costs,**kw):
    T,L,ids,w,s=_construct(alphabets,models,costs,**kw)
    return _result(T,ids,w,s,solve_game([[1]]*len(ids),L,regret=False))


def verify_controlled_acquisition(alphabets,models,costs,result,**kw):
    T,L,ids,w,s=_construct(alphabets,models,costs,**kw); cert=result['certificate']
    z=verify_game([[1]]*len(ids),L,cert['policy'],cert['prior'],regret=False)
    out=_result(T,ids,w,s,z)
    _require(canonical(out)==canonical(result),'controlled certificate mismatch')
    return out
