"""Exact synthetic controls; no clinical or empirical claims."""
from .rational_kernel import *
from .exact_real_contract import var,const,plus,times,scale,ser,atom,conj,disj
from .polynomial_average_benchmark import box
from fractions import Fraction as Q

def frac(n,d):return ratio(ser(n),ser(d))
def two_state():
    x=var(1,0);o=const(1,1);d=plus(o,x)
    return dict(dimension=1,domain=box(1),transitions=[[frac(o,d),frac(x,d)],[1,0]],initial=[1,0],rewards=[[0],[1]])
def removable():
    x=var(1,0);return dict(dimension=1,domain=box(1),transitions=[[frac(x,x)]],initial=[1],rewards=[[1]])
def negative():
    x=var(1,0);o=const(1,1);d=plus(const(1,-1),x,-1)
    return dict(dimension=1,domain=box(1),transitions=[[frac(const(1,-1),d),frac(scale(x,-1),d)],[1,0]],initial=[1,0],rewards=[[0],[1]])
def singular(open_domain=True):
    x,y=var(2,0),var(2,1);xx,yy=times(x,x),times(y,y);d=plus(xx,yy)
    return dict(dimension=2,domain=box(2,open_domain),transitions=[[frac(yy,d),frac(xx,d)],[frac(yy,d),frac(xx,d)]],initial=[1,0],rewards=[[0],[1]])
def irrational():
    x=var(1,0);o=const(1,1);d=plus(times(x,x),const(1,'1/8'));return dict(dimension=1,domain=box(1),transitions=[[1]],initial=[1],rewards=[[frac(x,plus(x,d))]])
def absorbing():
    x=var(1,0);o=const(1,1);d=plus(o,x);return dict(dimension=1,domain=box(1),transitions=[[1,0],[0,1]],initial=[frac(o,d),frac(x,d)],rewards=[[0],[1]])
def game():
    p,t=var(2,0),var(2,1);o=const(2,1);d=plus(o,t);n=plus(plus(p,t),scale(times(p,t),-2));return dict(policy_dimension=1,parameter_dimension=1,policy_domain=box(1),parameter_domain=box(1),transitions=[[1]],initial=[1],rewards=[[frac(n,d)]])
def nonconvex_game():
    p,t=var(2,0),var(2,1);o=const(2,1);tt=times(t,t);d=plus(o,tt);n=plus(tt,times(plus(o,p,-1),plus(o,scale(t,-2))));return game()|{'rewards':[[frac(n,d)]]}
def sign_changing():
    x=var(1,0);o=const(1,1);dom=conj(atom(plus(o,x),'ge'),atom(plus(o,x,-1),'ge'));return dict(dimension=1,domain=dom,transitions=[[frac(x,x)]],initial=[1],rewards=[[frac(times(x,x),x)]],pole_policy='exclude')
def rational_nonattainment():
    x=var(1,0);o=const(1,1);xx=times(x,x);d=plus(o,x);return dict(dimension=1,domain=box(1),transitions=[[frac(plus(d,xx,-1),d),frac(xx,d)],[frac(x,d),frac(o,d)]],initial=[0,1],rewards=[[0],[1]])
def case(k='rational_kernel_average',**kw):return dict(kind=k,**kw)
def cases():
    x=var(1,0);o=const(1,1);v=two_state();a=absorbing();r=removable();s=singular();irr=irrational();g=game();e=frac(o,x)
    return {
        'rational-average':case(**v),
        'rational-discounted':case('rational_kernel_discounted',**v,discount='1/2'),
        'rational-fixed':case('rational_kernel_fixed',**v,point=['1/2']),
        'rational-discounted-fixed':case('rational_kernel_fixed',**v,point=['1/2'],discount='1/2'),
        'negative-denominator':case(**negative()),
        'removable-reject':case(**r),
        'removable-exclude':case(**r,pole_policy='exclude'),
        'all-poles-excluded':case(**(r|{'domain':atom(x)}),pole_policy='exclude'),
        'pole-in-reward':case(**(v|{'rewards':[[0],[e]]})),
        'unbounded-reward':case(**(r|{'domain':atom(x,'gt'),'transitions':[[1]],'rewards':[[e]]})),
        'nonattained-at-pole':case(**(r|{'transitions':[[1]],'rewards':[[frac(times(x,x),x)]]}),pole_policy='exclude'),
        'invalid-negative':case(**(v|{'domain':{'op':'true'}}),pole_policy='exclude'),
        'invalid-row-sum':case(**(v|{'transitions':[[1,1],[1,0]]})),
        'invalid-initial':case(**(v|{'initial':[1,1]})),
        'directional-open':case(**s),
        'directional-punctured':case(**singular(False),pole_policy='exclude'),
        'irrational':case(**irr),
        'absorbing-mean':case(**a,criterion='limit'),
        'absorbing-cvar':case(**a,criterion='limit_cvar',alpha='1/2'),
        'absorbing-tail':case(**a,criterion='limit_tail',threshold='1/2'),
        'absorbing-excess':case(**a,criterion='limit_excess',threshold='1/2'),
        'strict-tail-atom':case(**(a|{'rewards':[[0],['1/2']]}),criterion='limit_tail',threshold='1/2'),
        'empty':case(**(v|{'domain':{'op':'false'}})),
        'budget':case(**v,limits={'max_cells':1}),
        'sign-changing':case(**sign_changing()),
        'nonattained-support':case(**rational_nonattainment()),
        'joint':case('rational_kernel_synthesis',**g),
        'joint-nonconvex-budget':case('rational_kernel_synthesis',**nonconvex_game(),limits={'max_projection':8}),
        'joint-guarantee':case('rational_kernel_guarantee',base=joint_model(**g)|{'discount':None},threshold='1/3'),
        'joint-undefined':case('rational_kernel_synthesis',**(g|{'rewards':[[frac(var(2,0),var(2,0))]]})),
    }
def jobs():
    from . import rational_kernel as m
    return {'rational-kernel/'+k:getattr(m,v['kind'])(**{a:b for a,b in v.items() if a!='kind'}) for k,v in cases().items()}
