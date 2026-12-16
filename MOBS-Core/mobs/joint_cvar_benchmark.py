"""Synthetic joint trajectory CVaR controls."""
from .joint_cvar import *
from .reactive_history_benchmark import coupled_flip,joint_reset

def mixture_gap():
    w=lambda c:dict(contexts=[[c],[c]],next=[[[[0,0],[1,0]]]]*2,losses=[[0],[1]],observations=1,fixed_action=0)
    return [['1/2']*2]*2,[w(0),w(1)],[1,0,0,0]

def cancellation():
    w=dict(contexts=[[0],[0]],next=[[[[1,0]]],[[[0,0]]]],losses=[[0],[1]],observations=1,fixed_action=0)
    return [[1]],[w,w],[0,1,0,0]

def nonreset():
    w=dict(contexts=[[0],[0]],next=[[[[0,0]]],[[[1,0]]]],losses=[['1/4'],['3/4']],observations=1,fixed_action=0)
    v=dict(contexts=[[0]],next=[[[[0,0]]]],losses=[[0]],observations=1,fixed_action=0)
    return [[1]],[w,v],['1/2','1/2']

def signed():
    w=lambda c:dict(contexts=[[0]],next=[[[[0,0]]]],losses=[[c]],observations=1,fixed_action=0)
    return [[1]],[w(0),w(1)],[1]

def hidden_reset(reveal=False):
    O=2 if reveal else 1;w=dict(contexts=[[0,0]]*3,next=[[[[1,0],[2,int(reveal)]]]*2,[[[0,0],[0,0]]]*2,[[[0,0],[0,0]]]*2],losses=[[0,0],[0,1],[1,0]],observations=O)
    v=dict(contexts=[[0]],next=[[[[0,0],[0,0]]]],losses=[[0]],observations=1,fixed_action=0)
    return [['1/2']*2],[w,v],[1,0,0]

def structural_reset():
    w=dict(contexts=[[0]]*3,next=[[[[1,0],[2,0]]],[[[0,0],[0,0]]],[[[0,0],[0,0]]]],losses=[[0],[0],[1]],observations=1,fixed_action=0)
    v=dict(contexts=[[1,1]],next=[[[[0,0],[0,1]],[[0,0],[0,1]]]],losses=[[0,1]],observations=2)
    return [['1/2']*2]*2,[w,v],[1,0,0]

def gap_options():return dict(stage_objective='table',cost_table=[[0],['1/2'],['3/4'],[1]])

def jobs():
    F=coupled_flip();G=mixture_gap();C=cancellation();R=joint_reset();N=nonreset();S=signed();out={}
    for t in ('pre','post'):
        for a in ('1','1/2'):
            for m in ('mixture','scenario'):
                out[f'joint-cvar/flip-{t}-{a.replace("/","_")}-{m}']=joint_trajectory_cvar(*F,2,timing=t,alpha=a,nature_risk=m,max_nodes=9)
    out.update({
      'joint-cvar/gap-scenario':joint_trajectory_cvar(*G,2,alpha='3/4',nature_risk='scenario',**gap_options()),
      'joint-cvar/gap-mixture':joint_trajectory_cvar(*G,2,alpha='3/4',**gap_options()),
      'joint-cvar/gap-initial':joint_trajectory_cvar(*G,2,alpha='3/4',max_nodes=1,**gap_options()),
      'joint-cvar/gap-discounted':joint_trajectory_discounted_cvar(*G,2,alpha='3/4',**gap_options()),
      'joint-cvar/cancellation-stage':joint_trajectory_cvar(*C,2),
      'joint-cvar/cancellation-total':joint_trajectory_cvar(*C,2,aggregation='trajectory_spread'),
      'joint-cvar/cancellation-regret':joint_trajectory_cvar(*C,2,aggregation='trajectory_max_regret'),
      'joint-cvar/cancellation-difference':joint_trajectory_cvar(*C,2,aggregation='trajectory_difference'),
      'joint-cvar/signed-negative':joint_trajectory_cvar(*S,2,aggregation='trajectory_difference'),
      'joint-cvar/signed-discounted':joint_trajectory_discounted_cvar(*S,3,aggregation='trajectory_difference'),
      'joint-cvar/flip-discounted-pre':joint_trajectory_discounted_cvar(*F,2,timing='pre'),
      'joint-cvar/flip-discounted-post':joint_trajectory_discounted_cvar(*F,2,timing='post'),
      'joint-cvar/flip-fixed':joint_trajectory_cvar(*F,2,timing='post',constraints=[dict(scope=[0,1],event=[[0,1],[1,0]],target=0)]),
      'joint-cvar/structural-reset':joint_trajectory_average_cvar(*structural_reset(),2,timing='post',alpha='1/20',blocks=[100,10000]),
      'joint-cvar/hidden-reset':joint_trajectory_average_cvar(*hidden_reset(),2,alpha='1/2',blocks=[1,100,10000]),
      'joint-cvar/revealed-reset':joint_trajectory_average_cvar(*hidden_reset(True),2),
      'joint-cvar/hidden-prefix':joint_trajectory_cvar(*hidden_reset(),2),
      'joint-cvar/average-reset':joint_trajectory_average_cvar(*R,2),
      'joint-cvar/average-flip':joint_trajectory_average_cvar(*F,2,timing='pre',blocks=[1,100,10000]),
      'joint-cvar/average-cancellation':joint_trajectory_average_cvar(*C,2,aggregation='trajectory_spread'),
      'joint-cvar/average-signed':joint_trajectory_average_cvar(*S,2,aggregation='trajectory_difference'),
      'joint-cvar/average-reset-rare':joint_trajectory_average_cvar(*R,2,alpha='1/100'),
      'joint-cvar/average-nonreset':joint_trajectory_average_cvar(*N,2),
      'joint-cvar/curve':joint_trajectory_cvar_profile(*F,2,timing='pre',alphas=['1','3/4','1/2','1/20'],max_nodes=9),
    });return out
