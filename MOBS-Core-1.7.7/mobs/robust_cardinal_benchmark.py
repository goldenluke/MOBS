"""Synthetic controls: cardinal witnesses projected from scenario-model pairs."""
from fractions import Fraction as Q
from .robust_cardinal import robust_cardinal_law as solve
from .conditional_benchmark import reveal,correlated,branch_cost
from .nonrectangular_benchmark import interior,interior_cost
from .profile_benchmark import collision,budget_conflict
from .expected_benchmark import optional
from .vector_adaptive_benchmark import block_collision
from .cardinal_benchmark import star,menu
from .dynamic_benchmark import leaf

def models():
    def m(t,g,**kw):return dict(kind='conditional_robust',trees=[t],g=g,**kw)
    def forced(t):return dict(t,stop=False)
    block=block_collision(2,2);t=block.pop('tree');g=block.pop('g')
    # Two distinct models with identical target-relevant uncertainty: add a
    # shared independent Bernoulli flag after each outcome (no effect on state).
    def flagged(t,p):
        n=len(t['actions'][next(iter(t['actions']))]['outcomes'][0]['M']);I=[[Q(int(i==j)) for j in range(n)] for i in range(n)]
        flag=dict(stop=False,actions={'flag':dict(cost=0,outcomes=[dict(M=[[z*v for v in row] for row in I],next=leaf()) for z in (p,1-p)])})
        return dict(stop=t['stop'],actions={a:dict(cost=v['cost'],outcomes=[dict(M=o['M'],next=flag) for o in v['outcomes']]) for a,v in t['actions'].items()})
    c=forced(collision(4));s=star(5);s['stop']=False
    return {
      'sharp-fixed-two-models':dict(kind='conditional_robust',trees=[flagged(c,Q(1,4)),flagged(c,Q(3,4))],g=[[0],[1]]*2,ambiguity='fixed',path_budget=1),
      'sharp-continuous':dict(kind='nonrectangular_robust',trees=[flagged(c,Q(1,4)),flagged(c,Q(3,4))],g=[[0],[1]]*2,path_budget=1),
      'sharp-vector':m(t,g,**block,ambiguity='tv',radius=0),
      'star-fixed':m(s,[[0]]+[[1]]*4,ambiguity='fixed'),
      'star-tv':m(s,[[0]]+[[1]]*4,ambiguity='tv',radius='1/20'),
      'star-global-only':m(s,[[0]]+[[1]]*4,ambiguity='tv',radius='1/20',profile=False),
      'menu-l1':m(forced(menu(6)),[[0,0],[1,2],[2,0],[0,1],[2,2],[1,0]],s=[1,2,1,2,1,2],ambiguity='fixed'),
      'rectangular':dict(kind='conditional_robust',trees=[correlated(0),correlated(1)],g=[[0],[1]],ambiguity='rectangular'),
      'continuous-interior':dict(kind='nonrectangular_robust',trees=[interior(0),interior(1)],g=[[0],[1]],initial=[[1,0],[0,1]]),
      'continuous-budget':dict(kind='nonrectangular_robust',trees=[interior_cost(0),interior_cost(1)],g=[[0],[1]],expected_budget='1/8'),
      'budget-conflict':m(budget_conflict(),[[0],[1]],expected_budget=0),
      'budget-correction':m(optional(),[[0],[1]],ambiguity='tv',radius='1/4',expected_budget='1/2'),
      'budget-feasible':m(branch_cost(),[[0],[1]],ambiguity='tv',radius='1/4',expected_budget='1/4'),
      'wasserstein':dict(kind='divergence_robust',trees=[reveal()],g=[[0],[1]],radius='1/4'),
      'kl-reverse':dict(kind='divergence_robust',trees=[reveal()],g=[[0],[1]],ambiguity='kl_reverse',radius='1/4'),
      'kl-forward':dict(kind='divergence_robust',trees=[reveal(Q(1,4))],g=[[0],[1]],ambiguity='kl_forward',radius='1/20'),
      'structural':m(reveal(),[[0],[1]],path_budget=0),
    }

def jobs():return {'robust-cardinal/'+k:solve(v) for k,v in models().items()}
