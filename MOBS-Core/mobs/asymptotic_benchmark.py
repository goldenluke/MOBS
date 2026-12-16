"""Synthetic average-cost, cardinal and nonuniform Abel/Cesaro controls."""
from fractions import Fraction as Q
from itertools import combinations
from .asymptotic import robust_average,asymptotic_profile
from .infinite_cardinal import aggregate_policies
from .infinite_benchmark import blind,reveal_after,reveal_before,memory
from .robust_infinite_benchmark import calibrated,noisy_reveal
from .profile_contract import key


def calibration_controller():
    # At time zero calibrate, then read using the model bit, then remember x forever.
    mem=[dict(action='calibrate',estimate=0,next={'0':1,'1':2}),dict(action='read',estimate=0,next={'0':3,'1':4}),dict(action='read',estimate=0,next={'0':4,'1':3}),dict(action='read',estimate=0,next={'0':3,'1':3}),dict(action='read',estimate=1,next={'0':4,'1':4})]
    return [dict(initial=0,memory=mem)]


def slow_segment():
    return dict(models=[blind([[1,0,0],[0,1,0],[0,0,1]]),blind([[0,1,0],[0,0,1],[0,0,1]])],g=[0,1,0],initial=[[1,0,0]],ambiguity='segment',grid=3)


def aggregate_control(n=6,k=4,q=2,r=2):
    from random import Random
    rng=Random(202620);g=[[0]*r,[1]*r];P={}
    for J in combinations(range(n),k):
        a=[rng.randint(0,5) for _ in range(q)];a[0]+=int(not sum(a));p=[Q(x,sum(a)) for x in a];dec=[[[Q(rng.randint(0,4),4) for _ in range(r)] for _ in range(3)] for e in range(q)];P[key(J)]=dict(weights=p,decoders=dec)
    return dict(n=n,k=k,targets=g,policies=P)


def jobs():
    J={};I=[[1,0],[0,1]];P=[[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)]];R=[[Q(1,2)]*2 for _ in range(2)]
    def add(name,m):J['asymptotic/'+name]=robust_average(**m)
    def prof(name,m,bs=(),full=True):J['asymptotic/'+name]=asymptotic_profile(m,discounts=bs,full=full)
    add('blind-static',dict(models=[blind(I)],g=[0,1]));add('blind-periodic',dict(models=[blind([[0,1],[1,0]])],g=[0,1]));add('blind-transient',dict(models=[blind([[0,1],[0,1]])],g=[0,1]));add('blind-reducible',dict(models=[blind([[1,0,0],[0,1,0],[Q(1,3),Q(2,3),0]])],g=[0,1,2],initial=[[0,0,1]]));add('blind-two-model-phases',dict(models=[blind(I),blind([[0,1],[1,0]])],g=[0,1],initial=[[1,0]]));add('reveal',dict(models=[reveal_after(P)],g=[0,1],controllers=memory()));add('before-reset',dict(models=[reveal_before(R)],g=[0,1],controllers=memory()));add('tv-exact',dict(models=[reveal_after(R)],g=[0,1],controllers=memory(),ambiguity='tv',radius='1/4',witnesses=[noisy_reveal(Q(1,4))]));add('tv-interval',dict(models=[reveal_after(R)],g=[0,1],controllers=memory(),ambiguity='tv',radius='1/4'));add('persistent-calibration',dict(models=[calibrated(0),calibrated(1)],g=[0,1],horizon=2,controllers=calibration_controller()));add('rectangular-calibration',dict(models=[calibrated(0),calibrated(1)],g=[0,1],horizon=2,ambiguity='rectangular',controllers=calibration_controller()));add('segment-nonuniform',slow_segment());add('mandatory-cost',dict(models=[blind(R,'1/3')],g=[2,2],gamma='1/2'));add('segment-general',dict(models=[calibrated(0),calibrated(1)],g=[0,1],ambiguity='segment',horizon=2))
    prof('profile-static',dict(models=[blind(I)],g=[0,1]),['1/2','3/4','9/10']);prof('profile-periodic',dict(models=[blind([[0,1],[1,0]])],g=[0,1]));prof('profile-persistent-learning',dict(models=[calibrated(0),calibrated(1)],g=[0,1],horizon=2,controllers=calibration_controller()),['1/2','3/4']);prof('profile-tv',dict(models=[reveal_after(R)],g=[0,1],controllers=memory(),ambiguity='tv',radius='1/4',witnesses=[noisy_reveal(Q(1,4))]),['1/2','3/4','9/10']);prof('profile-nonuniform-segment',slow_segment(),['3/4','9/10']);prof('profile-sparse-30',dict(models=[blind(I)],g=[0,1],initial=[[Q(i,29),1-Q(i,29)] for i in range(30)]),['3/4'],False)
    J['asymptotic/aggregation-vector']=aggregate_policies(**aggregate_control());J['asymptotic/aggregation-scalar']=aggregate_policies(**aggregate_control(5,2,1,1));return J
