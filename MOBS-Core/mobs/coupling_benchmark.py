"""Synthetic controls for exact witness coupling and prior recombination."""
from fractions import Fraction as Q
from .coupling import optimal_witness_coupling as solve
from .robust_cardinal_benchmark import models as old_models
from .multidimensional_benchmark import models as multi_models
from .dynamic_benchmark import leaf


def tilt_control(profile=False):
    parts=[[2,2,1,0,1,0],[0,1,1,0,1,2]];n=6
    t=dict(stop=False,actions={str(a):dict(cost=0,outcomes=[dict(M=[[int(i==j and P[i]==z) for j in range(n)] for i in range(n)],next=leaf()) for z in range(3)]) for a,P in enumerate(parts)})
    return dict(kind='conditional_robust',trees=[t],g=[[0],[2],[2],[2],[2],[1]],s=[1,2,3,1,3,1],ambiguity='fixed',profile=profile)


def models():
    old=old_models();m={k:old[k] for k in ('sharp-fixed-two-models','sharp-continuous','sharp-vector','star-global-only','rectangular','budget-correction','budget-conflict','continuous-budget','wasserstein','kl-reverse','kl-forward','structural')}
    m['menu-global-only']=old['menu-l1']|dict(profile=False)
    m['menu-full']=old['menu-l1']
    m['tilt-global']=tilt_control();m['tilt-full']=tilt_control(True)
    m['multidimensional']=dict(kind='multidimensional_robust',**multi_models()['polynomial-weights'])
    # Extra expensive plan; original plan's Bayes envelope dominates it everywhere.
    t=tilt_control()['trees'][0];a=t['actions']['0'];t['actions']['dominated']=dict(a,cost=1)
    m['dominated-plan']=tilt_control()|dict(trees=[t],gamma=1)
    from .smooth_benchmark import models as smooth_models
    from .l2_benchmark import models as l2_models
    sm=smooth_models();lm=l2_models()
    for k in ('quadratic-coarse','sharp-vector','tv-quadratic','budget-infeasible'):
        m['smooth-'+k]=dict(kind='smooth_robust',**sm[k])
    for k in ('tv-vector','hidden-triple','tetrahedron','expected-budget'):
        m['l2-'+k]=dict(kind='l2_robust',**lm[k])
    return m


def jobs():return {'coupling/'+k:solve(model=v) for k,v in models().items()}
