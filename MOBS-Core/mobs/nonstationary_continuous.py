"""Finite-horizon continuous drift: inner/outer parameter-path grids.
Exact verification via coverage and uniform coupling of both learner and oracle.
"""
from fractions import Fraction as Q
from itertools import product
from .protocol import need,canonical
from .adaptive_contract import rat
from .regret_contract import prepare,verify_regret
from .regret_continuous import family,interpolate,cover
from .nonstationary_contract import lift

def setup(vertices,dimension,grid,horizon,variation,discount=1,action_costs=None,budget=None):
    s=family(vertices,dimension,grid,horizon,discount,action_costs,budget)
    need(1<=horizon<=12,'positive horizon');v=rat(variation);need(0<=v<=horizon-1,'parameter variation')
    spec=dict(vertices=s['models'],dimension=dimension,grid=grid,horizon=horizon,variation=v,discount=s['discount'],action_costs=s['action_costs'],budget=s['budget'])
    points=list(product([Q(i,grid) for i in range(grid+1)],repeat=dimension))
    ms=[interpolate(s['models'],p) for p in points]
    D=[[max(abs(x-y) for x,y in zip(p,q)) for q in points] for p in points]
    outer=min(Q(horizon-1),v+Q(horizon-1,grid));inside=[];outside=[]
    def rec(path,spent):
        if len(path)==horizon:
            outside.append(path);need(len(outside)<=64,'outer grid exceeds 64 paths (no truncation)')
            if spent<=v:inside.append(path)
            return
        for j in range(len(points)):
            w=spent+(D[path[-1]][j] if path else 0)
            if w<=outer:rec(path+[j],w)
    rec([],Q(0))
    B,radii=cover(s,dimension,grid)
    return spec,ms,inside,outside,outer,B,radii

def summary(job):
    spec,ms,P,Qp,outer,B,radii=setup(**job['model']);results=[]
    for label,paths in [('inner',P),('outer',Qp)]:
        j=job[label+'_job'];need(j['kind']=='minimax_regret' and not j['profile'] and not j['compare_open_loop'],'grid job type')
        need(canonical(paths)==canonical(job[label+'_paths']),'grid path coverage')
        ss=prepare([lift(ms,p) for p in paths],spec['horizon'],spec['discount'],spec['action_costs'],spec['budget'])
        need(canonical(ss)==canonical(prepare(**j['model'])),'grid lift alignment');results.append(verify_regret(j))
    a,b=results;D=a['bounds'][0];U=min(sum(spec['discount']**t for t in range(spec['horizon'])),b['bounds'][1]+2*B);need(D<=U,'continuous drift bounds')
    return dict(bounds=[D,U],inner_bounds=a['bounds'],outer_bounds=b['bounds'],inner_paths=len(P),outer_paths=len(Qp),expanded_variation=outer,uniform_loss_error=B,regret_radius=2*B,radii=radii,certificates=1+sum(r['certificates'] for r in results),exact=int(D==U)+sum(r['exact'] for r in results))

def continuous_drift_regret(vertices,dimension,grid,horizon,variation,discount=1,action_costs=None,budget=None,rounds=32,tol='0'):
    from .regret import minimax_regret
    spec,ms,P,Qp,_,_,_=setup(vertices,dimension,grid,horizon,variation,discount,action_costs,budget)
    def solve(paths):return minimax_regret([lift(ms,p) for p in paths],horizon,spec['discount'],spec['action_costs'],spec['budget'],rounds=rounds,tol=tol)
    inner=solve(P);outer=inner if P==Qp else solve(Qp)
    j=dict(kind='continuous_drift_regret',model=spec,inner_paths=P,outer_paths=Qp,inner_job=inner,outer_job=outer);j['summary']=summary(j);return j

def verify_continuous_drift(job):
    r=summary(job);need(canonical(r)==canonical(job['summary']),'continuous drift summary');return r
