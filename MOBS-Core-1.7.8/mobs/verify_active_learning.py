"""Solver-independent reconstruction of exploration and posterior-policy certificates."""
from fractions import Fraction as Q
from .protocol import canonical,need
from .active_learning_contract import prepare_active,evaluate_active,design_summary
from .profile_contract import key,subsets
from .verify_profile import levels,difference
from .learning_contract import identifiability


def active_summary(o):
    need(set(o)=={'kind','model','subproblems','summary'},'active job fields');spec,trace,keep,L,post=prepare_active(**o['model']);need(canonical(spec)==canonical(o['model']),'active model mismatch')
    ans=dict(retained=keep,trace=trace,likelihood=L,posterior=post,coverage=1-spec['alpha'],identifiability=identifiability(spec['models'],spec['initial'],keep),certificates=0,exact=0)
    if not keep:
        need(o['subproblems']=={},'empty confidence set cannot plan');return ans|dict(status='empty',bounds=None)
    Js=[tuple(keep[i] for i in J) for J in subsets(len(keep))] if spec['profile'] else [tuple(keep)];need(set(o['subproblems'])=={key(J) for J in Js},'active subset coverage');raw={};fix={};reports={}
    for J in Js:
        row=o['subproblems'][key(J)];need(set(row)==({'adaptive','fixed'} if spec['compare_open_loop'] else {'adaptive'}),'active comparison coverage');r={}
        for name,c in row.items():
            v=evaluate_active(spec,keep,post,J,c,name=='fixed');r[name]=v;ans['certificates']+=v['certificates'];ans['exact']+=v['exact'];b=v['bounds'];a=(None,None,True) if b is None else (b[0],b[1],False);(raw if name=='adaptive' else fix)[frozenset(keep.index(j) for j in J)]=a
        reports[key(J)]=r
    full=reports[key(keep)];ans.update(status=full['adaptive']['status'],bounds=full['adaptive']['bounds'],first_decision=full['adaptive'].get('first_decision'),subproblem_reports=reports)
    if spec['compare_open_loop']:
        ans['open_loop_bounds']=full['fixed']['bounds'];ans['adaptivity_gain']=difference(raw[frozenset(range(len(keep)))],fix[frozenset(range(len(keep)))])
    if spec['profile']:
        ans['profile']=levels(raw,len(keep),Q(0),Q(0))[0]
        if fix:ans['open_loop_profile']=levels(fix,len(keep),Q(0),Q(0))[0]
    return ans


def verify_active_learning(o):
    r=active_summary(o) if o['kind']=='active_learn' else design_summary(o);need(canonical(r)==canonical(o['summary']),'active learning summary mismatch');return r
