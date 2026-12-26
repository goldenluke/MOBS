"""Global optimization of a fixed, continuously parameterized Markov kernel."""
from .global_average_contract import average_summary

def _job(kind,raw,objective,threshold,criterion,depth,resolution,cutoff,max_cells,alpha):
    j=dict(kind=kind,model=raw,objective=objective,threshold=threshold,criterion=criterion,alpha=alpha,depth=depth,resolution=resolution,cutoff=cutoff,max_cells=max_cells);j['summary']=average_summary(j);return j

def structural_global_average(marginals,worlds,initial,objective='max_regret',threshold=0,criterion='average_stage',constraints=None,depth=4,resolution=8,cutoff=48,max_cells=64,alpha="1/2"):
    return _job('structural_global_average',dict(marginals=marginals,worlds=worlds,initial=initial,constraints=constraints),objective,threshold,criterion,depth,resolution,cutoff,max_cells,alpha)

def parametric_global_average(transitions,rewards,initial,objective='max_regret',threshold=0,criterion='average_stage',depth=4,resolution=8,cutoff=48,max_cells=64,alpha="1/2"):
    return _job('parametric_global_average',dict(transitions=transitions,rewards=rewards,initial=initial),objective,threshold,criterion,depth,resolution,cutoff,max_cells,alpha)
