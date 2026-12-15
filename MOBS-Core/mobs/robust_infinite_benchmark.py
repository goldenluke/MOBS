"""Synthetic controls for robust discounted acquisition."""
from fractions import Fraction as Q
from .robust_infinite import robust_infinite
from .infinite_benchmark import blind,reveal_after,reveal_before,memory


def calibrated(b):
    I=[[1,0],[0,1]];Z=[[0,0],[0,0]]
    return {'calibrate':dict(cost=0,outcomes={str(o):I if o==b else Z for o in range(2)}),
            'read':dict(cost=0,outcomes={str(o):[[int(x==y and (x^b)==o) for y in range(2)] for x in range(2)] for o in range(2)})}


def noisy_reveal(e):
    return {'a':dict(cost=0,outcomes={str(o):[[Q(1,2)*((1-e) if o==y else e) for y in range(2)] for x in range(2)] for o in range(2)})}


def jobs():
    J={};P=[[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)]];R=[[Q(1,2)]*2 for _ in range(2)];I=[[1,0],[0,1]];g=[0,1]
    def add(name,models,**kw):J['robust-infinite/'+name]=robust_infinite(models,g,**kw)
    add('reveal-known',[reveal_after(P)],discount='3/4',horizon=1,controllers=memory())
    add('tv-zero',[reveal_after(P)],discount='3/4',horizon=1,controllers=memory(),ambiguity='tv',radius=0)
    add('tv-noisy-reveal',[reveal_after(R)],discount='3/4',horizon=1,controllers=memory(),ambiguity='tv',radius='1/4',witnesses=[noisy_reveal(Q(1,4))])
    add('tv-no-witness',[reveal_after(R)],discount='3/4',horizon=1,controllers=memory(),ambiguity='tv',radius='1/4')
    add('tv-blind-reset',[blind(R)],discount='3/4',horizon=1,ambiguity='tv',radius='1/4')
    add('fixed-calibration',[calibrated(0),calibrated(1)],discount='3/4',horizon=2)
    add('rectangular-calibration',[calibrated(0),calibrated(1)],discount='3/4',horizon=2,ambiguity='rectangular')
    for grid in (2,8,32):add('segment-calibration-grid-'+str(grid),[calibrated(0),calibrated(1)],discount='1/2',horizon=2,ambiguity='segment',grid=grid)
    add('rectangular-before-after',[reveal_after(R),reveal_before(R)],discount='3/4',horizon=1,controllers=memory(),ambiguity='rectangular')
    add('discount-zero',[calibrated(0),calibrated(1)],discount=0,horizon=1,ambiguity='segment')
    J['robust-infinite/constant-target-cost']=robust_infinite([blind(I,'1/3'),blind(R,'1/3')],[2,2],discount='3/4',gamma='1/2',horizon=1,ambiguity='rectangular')
    return J
