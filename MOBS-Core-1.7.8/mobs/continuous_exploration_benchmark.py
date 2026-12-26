"""Synthetic continuous-parameter controls. No empirical claims."""
from fractions import Fraction as Q
from itertools import product
from .continuous_exploration import continuous_exploration
from .learning_benchmark import coin
from .active_learning_benchmark import hidden_signal


def branching_control(x,y):
    # The probe draws a fair group, stored in the hidden state. Only its
    # matching second experiment reveals a Bernoulli observation of theta_j.
    A={}
    for a in ('probe','left','right'):
        O={o:[[Q(0)]*4 for _ in range(4)] for o in ('0','1','?')}
        for z in range(4):
            if a=='probe' and z==0:
                O['0'][0][1]=O['1'][0][2]=Q(1,2)
            elif (a,z) in (('left',1),('right',2)):
                p=x if z==1 else y;O['0'][z][3]=1-p;O['1'][z][3]=p
            else:O['?'][z][3]=Q(1)
        A[a]=dict(cost=1,outcomes=O)
    return A


def branching_family():return [branching_control(x,y) for x,y in product((0,1),repeat=2)]


def scalar_coin(p,cost=0):return {'a':dict(cost=cost,outcomes={'0':[[Q(p)]],'1':[[1-Q(p)]]})}


def models():
    A=[scalar_coin(0),scalar_coin(1)];B=[scalar_coin(0,1),scalar_coin(1,1)];C=[hidden_signal(0),hidden_signal(1)];base=dict(models=A,initial=[1],degrees=[1],splits=32,rounds=8)
    return {
        'no-data':base|dict(horizon=0),
        'bernoulli-one':base|dict(horizon=1,compare_open_loop=True),
        'bernoulli-two':base|dict(horizon=2,rounds=12),
        'coarse-grid':base|dict(horizon=1,grid=1),
        'adaptive-two-parameters':dict(models=branching_family(),initial=[1,0,0,0],degrees=[1,1],horizon=2,grid=2,splits=8,rounds=5,compare_open_loop=True),
        'expected-budget':base|dict(models=B,horizon=1,allow_stop=True,expected_budget='1/2'),
        'path-infeasible':base|dict(models=B,horizon=2,path_budget=1),
        'expected-infeasible':base|dict(models=B,horizon=2,expected_budget=1),
        'cost-penalty':base|dict(models=B,horizon=1,allow_stop=True,gamma='1/4'),
        'constrained-interval':base|dict(horizon=0,constraints=[[dict(powers=[1],coefficient=1),dict(powers=[0],coefficient='-1/4')],[dict(powers=[0],coefficient='3/4'),dict(powers=[1],coefficient=-1)]],seeds=[['1/4'],['1/2'],['3/4']]),
        'conditional-hidden':dict(models=C,initial=['1/2','1/2'],degrees=[1],episodes=[[['a','1'],['a','0']]],g=[0,1],recovery_weight=1,horizon=1,splits=32,rounds=5),
        'conditional-coin':base|dict(episodes=[[['a','0']]*3],horizon=1),
        'reset-after-log':base|dict(models=C,initial=['1/2','1/2'],episodes=[[['a','1'],['a','0']]],continuation=False,g=[0,1],recovery_weight=1,horizon=0),
        'hidden-recovery-only':dict(models=C,initial=['1/2','1/2'],degrees=[1],g=[0,1],parameter_weights=[0],recovery_weight=1,horizon=1,splits=16,rounds=4),
        'truncated':base|dict(horizon=2,grid=1,splits=0,rounds=1),
    }


def sensor_family():return [{'left':scalar_coin(x)['a'],'right':scalar_coin(y)['a']} for x,y in product((0,1),repeat=2)]


def jobs():
    from .continuous_design import continuous_experiment_design,fit_continuous_design
    out={'continuous-exploration/'+name:continuous_exploration(**kw) for name,kw in models().items()}
    A=[scalar_coin(0),scalar_coin(1)];a=continuous_experiment_design(A,[1],[1],[['a']],'1/2',splits=16);b=continuous_experiment_design(sensor_family(),[1],[1,1],[['left'],['right']],'1/2',splits=24);c=continuous_experiment_design([scalar_coin(0),scalar_coin(0)],[1],[1],[['a']],'1/2',splits=8)
    out.update({'continuous-exploration/design-coin':a,'continuous-exploration/design-sensors':b,'continuous-exploration/design-unidentifiable':c,'continuous-exploration/fit-sufficient':fit_continuous_design(a,[[4000,12000]],splits=16),'continuous-exploration/fit-small-sample':fit_continuous_design(a,[[1,3]],splits=8),'continuous-exploration/fit-sensors':fit_continuous_design(b,[[1000,3000],[3000,1000]],splits=24)})
    return out
