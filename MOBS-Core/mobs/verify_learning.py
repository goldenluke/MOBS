"""Recompute rational confidence sets and bind the exact downstream certificate."""
from .protocol import need,canonical
from .learning_contract import count_model,catalog,planning,identifiability
from .conditional_contract import prepare as finite_prepare
from .robust_infinite_contract import prepare as infinite_prepare


def bind(o,kind,kw):
    from .verify import verify_job
    d=o['downstream']
    if kind is None:need(d is None,'unexpected planning certificate');return None
    need(isinstance(d,dict) and d['kind']==kind,'planning certificate kind')
    spec=(finite_prepare(**kw) if kind=='conditional_robust' else infinite_prepare(**kw))[0]
    need(canonical(spec)==canonical(d['model']),'planning model not learned confidence set')
    return verify_job(d)


def summarize(o):
    need(set(o)=={'kind','model','downstream','summary'},'learning job fields');m=o['model']
    if o['kind']=='learn_kernel':
        need(set(m)=={'counts','g','s','alpha','anytime','plan'},'count learning fields')
        C,g,a,A,r,rows=count_model(m['counts'],m['g'],m['alpha'],m['anytime']);need(canonical(C)==canonical(m['counts']),'counts normalized')
        kind,kw=planning(A,g,m['s'],m['plan'],r) if m['plan'] is not None else (None,None)
        res=dict(nominal=A,row_statistics=rows,state_radii=r,unvisited_rows=sum(z['visits']==0 for z in rows),coverage=1-a,coverage_mode='all_visit_counts' if m['anytime'] else 'fixed_counts',status='confidence_set')
    else:
        need(o['kind']=='learn_catalog' and set(m)=={'models','g','s','training_initial','episodes','alpha','plan'},'catalog learning fields')
        A,g,I,a,trace,keep=catalog(m['models'],m['g'],m['s'],m['training_initial'],m['episodes'],m['alpha']);need(canonical(A)==canonical(m['models']),'catalog normalized')
        kind,kw=planning(A[keep[0]],g,m['s'],m['plan'],models=[A[j] for j in keep]) if m['plan'] is not None and keep else (None,None)
        res=dict(trace=trace,retained=keep,identifiability=identifiability(A,I,keep),coverage=1-a,coverage_mode='all_log_prefixes',status='confidence_set' if keep else 'empty')
    p=bind(o,kind,kw);res['planning']=p
    res['true_policy_upper']=p['bounds'][1] if p is not None and p['bounds'] is not None else None
    res['certificates']=p['certificates'] if p is not None else 0;res['exact']=p['exact'] if p is not None else 0
    return res


def verify_learning(o):
    r=summarize(o);need(canonical(r)==canonical(o['summary']),'learning summary mismatch');return r
