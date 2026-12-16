"""Synthetic controls for joint asymptotic synthesis; exact endpoints or explicit unknown."""
from .policy_parameter import policy_parameter_average,fsc_parameter_average,policy_parameter_profile,policy_parameter_guarantee,policy_parameter_fixed
from .policy_parameter_contract import model
from .polynomial_average_benchmark import box
from .exact_real_contract import var,const,plus,times,scale,ser,atom,conj,disj
from fractions import Fraction as Q

def gap():
    # p and t in [0,1]. Costs p*t^2 + (1-p)*(1-t)^2.
    p,t=var(2,0),var(2,1);one=const(2,1);u=plus(one,p,-1);v=plus(one,t,-1)
    f=plus(times(p,times(t,t)),times(u,times(v,v)))
    return dict(policy_dimension=1,parameter_dimension=1,policy_domain=box(1),parameter_domain=box(1),transitions=[[1]],initial=[1],rewards=[[ser(f)]])
def bilinear():
    p,t=var(2,0),var(2,1);one=const(2,1);r=plus(times(p,t),times(plus(one,p,-1),plus(one,t,-1)))
    return dict(gap(),rewards=[[ser(r)]])
def nonattainment():
    p,t=var(2,0),var(2,1);one=const(2,1);a=times(p,p);b=p
    return dict(gap(),transitions=[[ser(plus(one,a,-1)),ser(a)],[ser(b),ser(plus(one,b,-1))]],initial=[0,1],rewards=[[0],[1]])
def fsc_gap():
    t=var(1,0);u=plus(const(1,1),t,-1)
    return dict(parameter_dimension=1,parameter_domain=box(1),transitions=[[[1],[1]]],initial=[1],costs=[[ser(times(t,t)),ser(times(u,u))]],observations=[0])
def fsc_learning():
    # Signal state reveals fixed binary theta after one transition. Fully observable.
    t=var(1,0);u=plus(const(1,1),t,-1);row=[ser(u),ser(t)];dom=disj(atom(t),atom(u))
    return dict(parameter_dimension=1,parameter_domain=dom,transitions=[[row,row],[row,row]],initial=[1,0],costs=[[ser(t),ser(u)],[ser(t),ser(u)]],observations=[0,1])
def irrational():
    p,t=var(2,0),var(2,1);one=const(2,1);a=p;b=plus(times(p,p),const(2,Q(1,8)))
    return dict(gap(),policy_domain=conj(box(1),atom(plus(const(1,Q(3,4)),var(1,0),-1),'ge')),transitions=[[ser(plus(one,a,-1)),ser(a)],[ser(b),ser(plus(one,b,-1))]],initial=[1,0],rewards=[[1],[0]],orders=['cooperative'])
def absorption():
    p,t=var(2,0),var(2,1);one=const(2,1);q=times(p,t)
    return dict(gap(),transitions=[[0,ser(q),ser(plus(one,q,-1))],[0,1,0],[0,0,1]],initial=[1,0,0],rewards=[[0],[1],[0]],criterion='limit_cvar')
def collective():
    p,q,t=var(3,0),var(3,1),var(3,2);one=const(3,1);two=const(3,2)
    a=scale(times(plus(t,one,-1),plus(t,two,-1)),Q(1,2));b=scale(times(t,plus(t,two,-1)),-1);c=scale(times(t,plus(t,one,-1)),Q(1,2));w=plus(plus(one,p,-1),q,-1)
    f=plus(one,plus(plus(times(p,a),times(q,b)),times(w,c)),-1)
    x,y=var(2,0),var(2,1);dom=conj(atom(x,'ge'),atom(y,'ge'),atom(plus(plus(const(2,1),x,-1),y,-1),'ge'));z=var(1,0);sets=[atom(plus(z,const(1,i),-1)) for i in range(3)]
    m=model(2,1,dom,disj(*sets),[[1]],[1],[[ser(f)]],orders=['robust']);return dict(base=m,parameter_sets=sets)
def cases():
    p=var(1,0);t0=atom(p);t1=atom(plus(const(1,1),p,-1));m=model(**gap());bb=model(**bilinear());true={'op':'true'};false={'op':'false'}
    def j(k='policy_parameter_average',**kw):return dict(kind=k,**kw)
    return {
      'nonconvex-gap':j(**gap()),
      'bilinear':j(**bilinear()),
      'cooperative-only':j(**(gap()|dict(orders=['cooperative']))),
      'nonattainment':j(**nonattainment()),
      'irrational':j(**irrational()),
      'absorption-cvar':j(**absorption()),
      'absorption-tail':j(**(absorption()|dict(criterion='limit_tail',threshold='1/2'))),
      'empty-policy':j(**(gap()|dict(policy_domain=false))),
      'empty-nature':j(**(gap()|dict(parameter_domain=false))),
      'invalid-kernel':j(**(gap()|dict(transitions=[[2]]))),
      'budget':j(**(gap()|dict(limits={'max_cells':1}))),
      'open-policy':j(**(bilinear()|dict(policy_domain=atom(p,'gt'),parameter_domain=t1,orders=['robust']))),
      'fsc-gap':j('fsc_parameter_average',**fsc_gap()),
      'fsc-memory-update':j('fsc_parameter_average',**(fsc_gap()|dict(costs=[[1,0]])),memory=2,action_rows=[[[1,0]],[[0,1]]],update_rows=[[[None],[[1,0]]],[[[1,0]],[[1,0]]]],orders=['cooperative','robust']),
      'fsc-fixed':j('fsc_parameter_average',**fsc_gap(),action_rows=[[['1/2','1/2']]]),
      'fsc-hidden':j('fsc_parameter_average',**(fsc_learning()|dict(observations=[0,0]))),
      'fsc-informed':j('fsc_parameter_average',**fsc_learning()),
      'fsc-invalid-unused-action':j('fsc_parameter_average',**(fsc_gap()|dict(transitions=[[[1],[2]]])),action_rows=[[[1,0]]]),
      'guarantee-optimum':j('policy_parameter_guarantee',base=m,threshold='1/2'),
      'guarantee-impossible':j('policy_parameter_guarantee',base=m,threshold='49/100'),
      'guarantee-algebraic':j('policy_parameter_guarantee',base=bb,threshold={'polynomial':[-1,0,2],'root':2}),
      'fixed':j('policy_parameter_fixed',base=m,policy=['1/2'],parameter=['1/2']),
      'profile':j('policy_parameter_profile',base=bb,parameter_sets=[t0,t1]),
      'collective':j('policy_parameter_profile',**collective()),
      'positive-unbounded':j(**(gap()|dict(parameter_domain=atom(p,'gt'),rewards=[[ser(var(2,1))]]))),
      'negative-unbounded':j(**(gap()|dict(policy_domain=atom(p,'gt'),rewards=[[ser(scale(var(2,0),-1))]]))),
    }
def jobs():
    fs={f.__name__:f for f in (policy_parameter_average,fsc_parameter_average,policy_parameter_profile,policy_parameter_guarantee,policy_parameter_fixed)}
    return {'policy-parameter/'+k:fs[v['kind']](**{a:b for a,b in v.items() if a!='kind'}) for k,v in cases().items()}
