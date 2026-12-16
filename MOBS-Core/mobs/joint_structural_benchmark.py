"""Analytic and adversarial controls for joint policy/mechanism synthesis."""
from .joint_structural import *
from itertools import product

def binary(n=2):return [['1/2','1/2'] for _ in range(n)]
def fixed_zero():return dict(contexts=[[0]],next=[[[[0,0],[0,0]]]],losses=[[0]],observations=1,fixed_action=0)
def reveal(observe=True):
    # Phase 0: sample; phase 1: guess; both possible outcomes reset to phase 0.
    w=dict(contexts=[[0,0]]*3,next=[[[[1,0],[2,int(observe)]]]*2,[[[0,0],[0,0]]]*2,[[[0,0],[0,0]]]*2],losses=[[0,0],[0,1],[1,0]],observations=2 if observe else 1)
    return binary(1),[w,fixed_zero()],[1,0,0]
def flip():
    # The first controller decides whether to complement its bit, without observing it.
    w=dict(contexts=[[0,0]]*3,next=[[[[1,0],[2,0]]]*2,[[[0,0],[0,0]]]*2,[[[0,0],[0,0]]]*2],losses=[[0,0],[0,1],[1,0]],observations=1)
    v=dict(contexts=[[1]]*3,next=[[[[1,0],[2,0]]],[[[0,0],[0,0]]],[[[0,0],[0,0]]]],losses=[[0],[0],[1]],observations=1,fixed_action=0)
    return binary(),[w,v],[1]+[0]*8

def nonconvex():
    # At the third step, test two discordances or two agreements. d = P(U != V).
    def world(ctx,A,fixed=None):
        R=[];J=[]
        for i in range(7):
            dest=[[1,0],[2,0]] if i==0 else [[3+2*(i-1),0],[4+2*(i-1),0]] if i<=2 else [[0,0],[0,0]]
            J.append([dest]*A);R.append([0]*A)
        w=dict(contexts=[[ctx]*A]*7,next=J,losses=R,observations=1)
        if fixed is not None:w['fixed_action']=fixed
        return w
    W=[world(0,2),world(1,1,0)];cost=[]
    for x,y in product(range(7),repeat=2):
        if x>=3 and y>=3:
            d=(x-3)^(y-3);cost.append([int(d==3),int(d==0)])
        else:cost.append([0,0])
    return binary(),W,[1]+[0]*48,cost

def constraint(target):return dict(scope=[0,1],event=[[0,1],[1,0]],target=target)
def chain_profile():
    # Three compatible constraints force a discrepancy between the endpoints,
    # while every proper subset still admits perfect agreement.
    def w(c):return dict(contexts=[[c]]*3,next=[[[[1,0],[2,0]]],[[[0,0],[0,0]]],[[[0,0],[0,0]]]],losses=[[0],[0],[1]],observations=1,fixed_action=0)
    cs=[dict(scope=[i,i+1],event=[[0,1],[1,0]],target=1 if i==0 else 0) for i in range(3)]
    return binary(4),[w(0),w(3)],[1]+[0]*8,cs

def nonreset():
    w=dict(contexts=[[0]]*3,next=[[[[1,0],[2,0]]],[[[1,0],[1,0]]],[[[2,0],[2,0]]]],losses=[[0],['1/4'],['3/4']],observations=1,fixed_action=0)
    return binary(1),[w,fixed_zero()],[1,0,0]

def jobs():
    M,W,I,C=nonconvex();F=flip();R=reveal();return {
      'joint/reveal':joint_structural(*R,2),
      'joint/open-loop':joint_structural(*R,2,open_loop=True),
      'joint/hidden':joint_structural(*reveal(False),2),
      'joint/reset-discounted':joint_structural_reset_discounted(*reveal(False),2),
      'joint/block-reset':joint_structural_average_bounds(*reveal(False),2),
      'joint/block-nonreset':joint_structural_average_bounds(*nonreset(),2),
      'joint/reset-average':joint_structural_reset_average(*R,2),
      'joint/reset-hidden':joint_structural_reset_average(*reveal(False),2),
      'joint/reset-conditional':joint_structural_reset_average(*F,2,mode='conditional'),
      'joint/flip-marginal':joint_structural(*F,2),
      'joint/flip-stationary':joint_structural(*F,2,mode='stationary'),
      'joint/flip-conditional':joint_structural(*F,2,mode='conditional'),
      'joint/flip-iid':joint_structural(*F,2,mode='iid',depth=2),
      'joint/flip-factor':joint_structural(*F,2,mode='factored_iid',groups=[[0],[1]]),
      'joint/flip-shared':joint_structural(*F,2,constraints=[constraint(0)]),
      'joint/flip-anticorrelation':joint_structural(*F,2,constraints=[constraint(1)]),
      'joint/flip-gain-risk':joint_structural(*F,2,criterion='gain_risk'),
      'joint/flip-tail':joint_structural(*F,2,objective='tail',threshold='1/4'),
      'joint/discounted-2':joint_structural_discounted(*R,2),
      'joint/discounted-3':joint_structural_discounted(*reveal(False),3),
      'joint/nonconvex-coarse':joint_structural(M,W,I,3,mode='iid',objective='table',cost_table=C,depth=0),
      'joint/nonconvex-fine':joint_structural(M,W,I,3,mode='iid',objective='table',cost_table=C,depth=4),
      'joint/nonconvex-marginal':joint_structural(M,W,I,3,objective='table',cost_table=C),
      'joint/nonconvex-factor':joint_structural(M,W,I,3,mode='factored_iid',groups=[[0],[1]],objective='table',cost_table=C),
      'joint/nonconvex-reset':joint_structural_reset_average(M,W,I,3,objective='table',cost_table=C),
      'joint/profile':joint_structural_profile(*chain_profile()[:3],2,constraints=chain_profile()[3]),
    }
