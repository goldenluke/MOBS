"""Synthetic controls for unrestricted reactive synthesis."""
from .reactive_history import *
from .endogenous_benchmark import lockin_models,state_models
from .nonstationary_benchmark import mode_catalog

def coupled_flip():
    w=dict(contexts=[[0,0]]*2,next=[[[[0,0],[1,0]],[[1,0],[0,0]]]]*2,losses=[[0,0],[1,1]],observations=1)
    v=dict(contexts=[[1]]*2,next=[[[[0,0],[1,0]]]]*2,losses=[[0],[1]],observations=1,fixed_action=0)
    return [['1/2']*2]*2,[w,v],[1,0,0,0]

def regenerate(reveal=False):
    O=['0','1'] if reveal else ['o'];row=[0,Q(1,2),0,0,0,Q(1,2)] if reveal else [0,Q(1,2),Q(1,2)];reset=[1,0,0,0,0,0] if reveal else [1,0,0];return [dict(n_states=3,actions=['a','b'],observations=O,initial=[1,0,0],rows=[row,reset,reset]*2,losses=[[0,0,1],[0,1,0]])]

def absorbing():return [dict(n_states=2,actions=['a'],observations=['o'],initial=['1/2','1/2'],rows=[[1,0],[0,1]],losses=[['1/4','3/4']])]

def joint_reset():
    # Two worlds, fixed actions, deterministic alternating states and one shared type.
    w=dict(contexts=[[0],[0]],next=[[[[1,0]]],[[[0,0]]]],losses=[[0],[1]],observations=1,fixed_action=0)
    v=dict(contexts=[[0]],next=[[[[0,0]]]],losses=[[0]],observations=1,fixed_action=0)
    return [[1]],[w,v],[1,0]

def jobs():
    M=mode_catalog();L=lockin_models();R=regenerate();F=coupled_flip();S=state_models(False);out={}
    for t in ('pre','post'):
        for o in ('risk','policy_regret','tail','excess'):
            out[f'reactive/{t}-{o}']=reactive_history(M,2,timing=t,objective=o,threshold='1/2',compare_pure=True)
        out[f'reactive/password-{t}']=reactive_password(timing=t,horizon=3)
        out[f'reactive/password-finite-{t}']=reactive_history(L,3,timing=t,objective='policy_regret')
        out[f'reactive/markov-{t}']=reactive_markov(M,discount=1,timing=t)
        out[f'reactive/joint-{t}']=reactive_joint(*F,2,timing=t,compare_pure=True)
    out.update({
      'reactive/quantile':reactive_quantile(M,2,timing='pre',alpha='1/4'),
      'reactive/discounted-tail':reactive_discounted_tail(M,3,timing='post',threshold='1/2'),
      'reactive/discounted-risk':reactive_discounted(M,3,timing='pre'),
      'reactive/discounted-regret':reactive_discounted(L,3,timing='post',objective='policy_regret'),
      'reactive/regret-reset-unrestricted':reactive_block_average(L,1,timing='pre',objective='policy_regret'),
      'reactive/regret-reset-local':reactive_block_average(L,1,timing='pre',objective='policy_regret',adversary_scope='block_local'),
      'reactive/regret-reset-local-discounted':reactive_reset_discounted(L,2,timing='post',objective='policy_regret',adversary_scope='block_local'),
      'reactive/reset-hidden':reactive_block_average(R,2),
      'reactive/reset-reveal':reactive_block_average(regenerate(True),2),
      'reactive/reset-discounted':reactive_reset_discounted(R,2),
      'reactive/nonreset':reactive_block_average(absorbing(),2),
      'reactive/state-blind':reactive_history(S,2,timing='pre'),
      'reactive/state-informed':reactive_history(S,2,timing='pre',state_information=True),
      'reactive/open-comparator':reactive_history(regenerate(True),2,objective='policy_regret',reference='open_loop'),
      'reactive/markov-discounted':reactive_markov(absorbing(),discount='1/2',potential=['1/2','3/2'],iterations=0),
      'reactive/markov-multichain':reactive_markov(absorbing(),discount=1),
      'reactive/polytope':reactive_polytope(M,2,equalities=[[1,0]],targets=['1/2']),
      'reactive/polytope-free':reactive_polytope(M,2,timing='pre',objective='policy_regret'),
      'reactive/profile':reactive_history_profile(mode_catalog(3),1,timing='pre',objective='risk'),
      'reactive/joint-discounted':reactive_joint_discounted(*F,2,timing='pre'),
      'reactive/joint-tail':reactive_joint(*F,2,timing='pre',objective='tail',threshold=0),
      'reactive/joint-shared':reactive_joint(*F,2,timing='post',constraints=[dict(scope=[0,1],event=[[0,1],[1,0]],target=0)]),
      'reactive/joint-reset':reactive_joint_reset(*joint_reset(),2),
    });return out
