"""Synthetic controls for counterfactual coupling identification and regret."""
from .counterfactual import (counterfactual_transport as transport,counterfactual_process as process,counterfactual_regret as regret,counterfactual_quantile as quantile,counterfactual_profile as profile,counterfactual_cvar_transport as cvar)
from .endogenous_benchmark import lockin_models,state_models
from .endogenous_tail_benchmark import tied_oracles
from .nonstationary_benchmark import mode_catalog
from .regret_benchmark import coin
from .tail_regret_benchmark import forced_model

def delayed_randomness():
    return ({'initial':[1], 'losses':[[0],[0,0],[0,1]],'transitions':[[['1/2','1/2']],[[1,0],[0,1]]]},
            {'initial':[1], 'losses':[[0],[0],[0,1]],'transitions':[[[1]],[['1/2','1/2']]]})

def jobs():
    B=[[0,'1/2'],[1,'1/2']];R=[[0,'9/10'],[1,'1/10']];L=lockin_models();M=mode_catalog();early,late=delayed_randomness()
    out={
        'counterfactual/bernoulli-tail':transport(B,B),
        'counterfactual/bernoulli-mean':transport(B,B,objective='mean'),
        'counterfactual/rare-tail':transport(R,R),
        'counterfactual/heterogeneous-tail':transport([[0,'1/3'],[1,'2/3']],[[0,'3/4'],[1,'1/4']]),
        'counterfactual/strict-atom':transport(B,B,threshold=1),
        'counterfactual/negative-threshold':transport(B,B,threshold='-1/2'),
        'counterfactual/excess':transport(B,B,objective='excess',threshold='1/4'),
        'counterfactual/cvar-half':cvar(B,B,alpha='1/2'),
        'counterfactual/cvar-quarter':cvar(B,B,alpha='1/4'),
        'counterfactual/cvar-mean':cvar(B,R,alpha=1),
        'counterfactual/delayed-randomness':process(early,late,initial='shared'),
        'counterfactual/delayed-excess':process(early,late,initial='shared',objective='excess',threshold='1/4'),
        'counterfactual/delayed-mean':process(early,late,initial='shared',objective='mean'),
        'counterfactual/synchronous':process(early,early,initial='shared'),
        'counterfactual/lockin-quantile':quantile(L,3,timing='post',max_switches=0,alpha='1/20'),
        'counterfactual/lockin-quantile-boundary':quantile(L,3,timing='post',max_switches=0,alpha='1/2'),
        'counterfactual/limited':regret(L,3,timing='post',max_switches=0,max_adversaries=1),
        'counterfactual/profile-three':profile(mode_catalog(3),1,timing='post'),
        'counterfactual/mean':regret(M,2,timing='post',objective='mean'),
        'counterfactual/hidden-state':regret(state_models(),2,timing='pre',state_information=True,threshold='1/2'),
        'counterfactual/rare-shared-initial':regret([forced_model()],3,coupling='causal',initial_coupling='shared'),
        'counterfactual/rare-quantile':quantile([forced_model()],3,coupling='causal',initial_coupling='free',alpha='1/20'),
        'counterfactual/lockin-excess':regret(L,3,timing='post',max_switches=0,threshold=1,objective='excess'),
        'counterfactual/tie-first':regret([tied_oracles()],1,reference='first_optimal'),
        'counterfactual/tie-worst':regret([tied_oracles()],1,reference='worst_optimal'),
    }
    for mode in ('terminal','causal','shared_uniform','independent'):
        out[f'counterfactual/rare-{mode}']=regret([forced_model()],3,coupling=mode,initial_coupling='free')
        out[f'counterfactual/noisy-{mode}']=regret([coin('3/4'),coin('1/4')],2,coupling=mode,timing='post',threshold='1/4')
    return out
