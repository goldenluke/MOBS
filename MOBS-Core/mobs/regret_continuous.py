"""Certified continuous-catalog extension via multilinear interpolation and coupling.
The verifier checks the grid, and bounds *both* the learner and the oracle.
"""
from fractions import Fraction as Q
from itertools import product,combinations
from math import prod
from .protocol import need,canonical
from .adaptive_contract import rat
from .regret_contract import prepare,verify_regret


def family(vertices,dimension,grid,horizon,discount=1,action_costs=None,budget=None):
    need(type(dimension)is int and 1<=dimension<=3 and type(grid)is int and grid>=1 and (grid+1)**dimension<=64,'grid size')
    s=prepare(vertices,horizon,discount,action_costs,budget);V=s['models'];need(len(V)==2**dimension,'one vertex per binary index');m=V[0];need(all(x['n_states']==m['n_states'] for x in V),'common state space');return s

def interpolate(V,theta):
    w=[prod(t if j else 1-t for t,j in zip(theta,b)) for b in product((0,1),repeat=len(theta))];m=V[0]
    return dict(n_states=m['n_states'],actions=m['actions'],observations=m['observations'],initial=[sum(q*v['initial'][i] for q,v in zip(w,V)) for i in range(m['n_states'])],rows=[[sum(q*v['rows'][i][j] for q,v in zip(w,V)) for j in range(len(r))] for i,r in enumerate(m['rows'])],losses=[[sum(q*v['losses'][i][j] for q,v in zip(w,V)) for j in range(len(r))] for i,r in enumerate(m['losses'])])

def tv(a,b):return sum(abs(x-y) for x,y in zip(a,b))/2

def cover(s,d,m):
    V=s['models'];pairs=list(combinations(V,2));eta=1-(1-Q(1,2*m))**d
    di=max(tv(a['initial'],b['initial']) for a,b in pairs)*eta
    dk=max(tv(x,y) for a,b in pairs for x,y in zip(a['rows'],b['rows']))*eta
    dl=max(abs(x-y) for a,b in pairs for ra,rb in zip(a['losses'],b['losses']) for x,y in zip(ra,rb))*eta
    B=sum(s['discount']**t*min(Q(1),1-(1-di)*(1-dk)**t+dl) for t in range(s['horizon']))
    return B,dict(initial=di,kernel=dk,loss=dl)

def continuous_summary(job):
    spec=job['model'];d=spec['dimension'];m=spec['grid'];s=family(**spec);inner=job['grid_job'];r=verify_regret(inner);need(not inner['profile'] and not inner['compare_open_loop'],'grid job class');points=list(product([Q(i,m) for i in range(m+1)],repeat=d));ss=s|{'models':[interpolate(s['models'],p) for p in points]};need(canonical(ss)==canonical(inner['model']),'grid alignment');B,radii=cover(s,d,m);D,U=r['bounds'];U=min(sum(s['discount']**t for t in range(s['horizon'])),U+2*B);return dict(bounds=[D,U],grid_bounds=r['bounds'],grid_points=len(points),uniform_loss_error=B,regret_radius=2*B,radii=radii,certificates=r['certificates']+1,exact=r['exact']+int(D==U))

def continuous_regret(vertices,dimension,grid,horizon,discount=1,action_costs=None,budget=None,rounds=32,tol='0'):
    from .regret import minimax_regret
    s=family(vertices,dimension,grid,horizon,discount,action_costs,budget);V=s['models'];spec=dict(vertices=V,dimension=dimension,grid=grid,horizon=horizon,discount=s['discount'],action_costs=s['action_costs'],budget=s['budget']);points=product([Q(i,grid) for i in range(grid+1)],repeat=dimension);j=minimax_regret([interpolate(V,p) for p in points],horizon,s['discount'],s['action_costs'],s['budget'],rounds=rounds,tol=tol);job=dict(kind='continuous_regret',model=spec,grid_job=j);job['summary']=continuous_summary(job);return job

def verify_continuous_regret(job):
    r=continuous_summary(job);need(canonical(r)==canonical(job['summary']),'continuous regret summary');return r
