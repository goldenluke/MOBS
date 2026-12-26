"""MOBS own CAD interfaces. Install the 'cad' extra for exact algebraic arithmetic."""
from .cad_contract import raw_eliminate,run,endpoint,optimize_model,options,profile

def cad_eliminate(dimension,formula,quantifiers=None,free_variables=None,limits=None):
    m=raw_eliminate(dimension,formula,quantifiers,free_variables,limits);r,c,_=run(m);return dict(kind='cad_eliminate',model=m,summary=r,certificate=c)

def cad_optimize(dimension,domain,objective,sense='min',limits=None):
    m=dict(dimension=dimension,domain=domain,objective=objective,sense=sense,limits=options(limits or {}));r,c,qe=endpoint(optimize_model(**m),sense);r['elimination']=qe;return dict(kind='cad_optimize',model=m,summary=r,certificate=c)

def cad_profile(dimension,domain,constraints,limits=None):
    m=dict(dimension=dimension,domain=domain,constraints=constraints,limits=options(limits or {}));r,c=profile(m);return dict(kind='cad_profile',model=m,summary=r,certificate=c)

def cad_quantified_optimum(dimension,formula,quantifiers,sense='min',value_variable=0,limits=None):
    from .protocol import need
    need(sense in ('min','max'),'sense');m=dict(elimination=raw_eliminate(dimension,formula,quantifiers,[value_variable],limits),sense=sense);r,c,qe=endpoint(m['elimination'],sense);r['elimination']=qe;return dict(kind='cad_quantified_optimum',model=m,summary=r,certificate=c)

def dynamic_job(m,k):
    from .exact_dynamic_contract import compile_problem
    from .automatic_algebraic_contract import game_model
    from .cad_contract import affine_reduce,symbolic,transform_formula
    from .exact_real_contract import const,ser
    from .protocol import need
    from fractions import Fraction as Q
    raw=m['causal'];lim=m['limits']
    if k=='cad_dynamic_causal':
        a=raw['analysis'];need(a in ('audit','bounds','feasibility'),'causal analysis');d,f,obj,_=compile_problem(raw,a)
        if a=='feasibility':
            d,f,_=affine_reduce(d,f,ser(const(d,0)));r,c,_=run(raw_eliminate(d,f,limits=lim));return dict(r,analysis=a),c
        r,c,qe=endpoint(optimize_model(d,f,obj,'min' if a=='audit' else raw['sense'],lim),'min' if a=='audit' else raw['sense']);return dict(r,analysis=a,elimination=qe),c
    need(k=='cad_dynamic_game','CAD dynamic job kind');d,f,_,P=compile_problem(raw,'feasibility');d,f,_=affine_reduce(d,f,ser(const(d,0)));fr,fc,_=run(raw_eliminate(d,f,limits=lim));cert=dict(feasibility=fc,game=None)
    if fr['truth'] is not True:return dict(status='infeasible' if fr['truth'] is False else 'unknown',value=None,attainment='undetermined',certificates=1,exact=fr['exact'],feasibility=fr),cert
    v,_,_=game_model(raw|dict(timeout_ms=2000,isolation_bits=32));d=v['dimension'];sp,xs,expression=symbolic(d);groups=[];start=1
    for n in list(P.M.dims)+[len(raw['scores'])]:
        groups.append(list(range(start,start+n)));start+=n
    need(start==d,'compiled simplex layout');remove={g[-1] for g in groups};keep=[i for i in range(d) if i not in remove];subs={xs[g[-1]]:1-sum(xs[i] for i in g[:-1]) for g in groups};ys=[xs[i] for i in keep]
    def rewrite(p):return [dict(powers=list(e),coefficient=Q(int(c.p),int(c.q))) for e,c in sorted(sp.Poly(p.subs(subs,simultaneous=True),*ys,domain=sp.QQ).terms()) if c]
    f=transform_formula(v['formula'],expression,rewrite);qs=[]
    for q in v['quantifiers']:
        indices=[keep.index(i) for i in q['variables'] if i in keep]
        if indices:qs.append(dict(kind=q['kind'],variables=indices))
    r,c,qe=endpoint(raw_eliminate(len(keep),f,qs,[0],lim),'min');cert['game']=c;return dict(r,elimination=qe,feasibility=fr,certificates=r['certificates']+1,exact=r['exact']+1),cert

def cad_dynamic_causal(graph,worlds,horizon,analysis='audit',constraints=None,objective=None,sense='min',limits=None):
    m=dict(causal=dict(graph=graph,worlds=worlds,horizon=horizon,analysis=analysis,constraints=constraints or [],objective=objective,sense=sense),limits=options(limits or {}));k='cad_dynamic_causal';r,c=dynamic_job(m,k);return dict(kind=k,model=m,summary=r,certificate=c)

def cad_dynamic_game(graph,worlds,horizon,scores,constraints=None,limits=None):
    m=dict(causal=dict(graph=graph,worlds=worlds,horizon=horizon,analysis='game',scores=scores,constraints=constraints or []),limits=options(limits or {}));k='cad_dynamic_game';r,c=dynamic_job(m,k);return dict(kind=k,model=m,summary=r,certificate=c)
