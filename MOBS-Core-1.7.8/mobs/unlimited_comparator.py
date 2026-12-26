"""Full-history oracle bounds and minimax regret against unrestricted comparators."""
from fractions import Fraction as Q
from itertools import combinations
from .adaptive_contract import rat
from .protocol import need
from .endogenous_tail import propose_matrix
from .unlimited_comparator_contract import (collapse,oracle_summary,game_data,game_summary,profile_summary,quantile_summary,passive_summary,passive_pair_summary,passive_action,passive_data,binary_summary,oscillation_summary)


def unlimited_oracle(models,rule=None,criterion='discounted',discount='9/10',horizon=4,tails=None):
    raw=dict(models=models,rule=rule,criterion=criterion,discount=rat(discount),horizon=horizon,tails=tails)
    job=dict(kind='unlimited_oracle',model=raw);job['summary']=oracle_summary(job);return job


def unlimited_comparator_game(models,controllers,rules=None,criterion='average',discount='9/10',horizon=4,tails=None,objective='mean',threshold=0):
    raw=dict(models=models,controllers=controllers,rules=rules,criterion=criterion,discount=rat(discount),horizon=horizon,tails=tails,objective=objective,threshold=rat(threshold))
    data=game_data(raw);L,U=data[:2];w=propose_matrix(U)['learner_weights'];v=propose_matrix(L);p=[Q(0)]*len(L)
    for i,x in zip(v['rows'],v['adversary_weights']):p[i]=x
    job=dict(kind='unlimited_comparator_game',model=raw,weights=w,prior=p);job['summary']=game_summary(job,data);return job


def unlimited_comparator_profile(models,controllers,rules=None,**kwargs):
    field='models' if rules is None else 'rules';items=models if rules is None else rules;need(1<=len(items)<=5,'profile size')
    root=unlimited_comparator_game(models,controllers,rules,**kwargs);raw=root['model'];subs={}
    for k in range(1,len(items)+1):
        for J in combinations(range(len(items)),k):
            subs[','.join(map(str,J))]=root if k==len(items) else unlimited_comparator_game(**(raw|{field:[items[j] for j in J]}))
    job=dict(kind='unlimited_comparator_profile',model=raw,subproblems=subs);job['summary']=profile_summary(job);return job


def unlimited_comparator_quantile(models,controllers,rules=None,alpha='1/20',horizon=4,tails=None):
    raw=dict(models=models,controllers=controllers,rules=rules,criterion='average',discount=Q(9,10),horizon=horizon,tails=tails,objective='tail',threshold=Q(0))
    a=rat(alpha);need(0<=a<1,'alpha');*_,pts=game_data(raw);need(1<=len(pts)<=256,'quantile support cap')
    checks=[unlimited_comparator_game(**(raw|{'threshold':u})) for u in pts]
    job=dict(kind='unlimited_comparator_quantile',model=raw,alpha=a,checks=checks);job['summary']=quantile_summary(job);return job


def unlimited_passive_oracle(models,rule=None):
    raw=dict(models=models,rule=rule);return dict(kind='unlimited_passive_oracle',model=raw,summary=passive_summary(**raw))


def history_action(models,counts,rule=None):
    """Action label of an explicit unlimited-history optimal-average comparator
    in the passive static-type family. Counts are sufficient, not bounded memory.
    For arbitrarily long histories, maintain counts as Python integers and call
    this routine up to its explicit arithmetic work cap."""
    m=collapse(models,rule);return m['actions'][passive_action(m,counts)]


def unlimited_binary_memory(p='3/4',memory_radius=2,denominator=2,discount='9/10',bits=64,horizon=20):
    raw=dict(p=rat(p),memory_radius=memory_radius,denominator=denominator,discount=rat(discount),bits=bits,horizon=horizon);return dict(kind='unlimited_binary_memory',model=raw,summary=binary_summary(**raw))


def unlimited_oscillation(blocks=8):
    raw=dict(blocks=blocks);return dict(kind='unlimited_oscillation',model=raw,summary=oscillation_summary(**raw))


class BinaryHistoryComparator:
    """Executable policy with unbounded integer memory (no horizon cap).
    Ties choose action zero by default; the equal-prior Bayes risk is unchanged.
    Call observe after each decision, with signal 0 or 1."""
    def __init__(self):self.balance=0
    def action(self):return int(self.balance>0)
    def observe(self,signal):
        need(type(signal)is int and signal in (0,1),'binary signal');self.balance+=2*signal-1


def unlimited_passive_pair(models,controller,rule=None,initial='shared',objective='tail',threshold=0,alpha='1/20',max_thresholds=16):
    raw=dict(models=models,controller=controller,rule=rule,initial=initial,objective=objective,threshold=rat(threshold),alpha=rat(alpha),max_thresholds=max_thresholds)
    return dict(kind='unlimited_passive_pair',model=raw,summary=passive_pair_summary(**raw))


class PassiveHistoryComparator:
    """Streaming full-history group classifier; memory precision may grow.
    Exact rational likelihood update, no horizon cap. Impossible signals reject.
    """
    def __init__(self,models,rule=None):
        m=collapse(models,rule);_,self.groups,_=passive_data(m);self.actions=m['actions'];self.observations=m['observations'];self.weights=[g['mass'] for g in self.groups]
    def action(self):
        i=max(range(len(self.weights)),key=self.weights.__getitem__);return self.actions[self.groups[i]['action']]
    def observe(self,observation):
        need(observation in self.observations,'unknown observation');i=self.observations.index(observation)
        w=[x*g['observation_law'][i] for x,g in zip(self.weights,self.groups)];z=sum(w);need(z>0,'impossible observation under model');self.weights=[x/z for x in w]
