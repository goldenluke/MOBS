"""Abstract dynamic causal controls; no domain-specific data."""
from .dynamic_causal import *

def S(*events,constant=0):return dict(constant=constant,terms=[dict(weight=w,event=e) for w,e in events])
def ev(t,n,v,w='f'):return [[t,w,n,v]]
def prob(t,n,v=1,w='f'):return S((1,ev(t,n,v,w)))
def mean(s):return dict(kind='mean',score=s)
def source(n,initial,rows):return dict(name=n,size=2,initial=initial,transitions=[rows])
def node(n,ps,t,initial=0):return dict(name=n,size=2,initial=initial,parents=ps,tables=[t])
def iid(n='U',p='p'):return source(n,p,[p,p])
def persistent(n='U',p=None):return source(n,['1/2','1/2'] if p is None else p,[[1,0],[0,1]])
def graph(sources,nodes,params=None,period=1):return dict(period=period,parameters={} if params is None else params,sources=sources,nodes=nodes)
W={'f':[{}]}
def binary(typ='iid',unknown=False):
    p='p' if unknown else ['1/2','1/2'];u=iid(p=p) if typ=='iid' else persistent(p=p) if typ=='persistent' else source('U',p,[[0,1],[1,0]])
    return graph([u],[node('X',[['U',0]],[0,1])],{'p':2} if unknown else None),W

def two_sources(unknown=False):
    p,q=('p','q') if unknown else (['1/2','1/2'],['1/2','1/2']);return graph([persistent('U',p),persistent('V',q)],[node('X',[['U',0]],[0,1]),node('Y',[['V',0]],[0,1]),node('Z',[['X',0],['Y',0]],[0,1,1,0])],{'p':2,'q':2} if unknown else None),W

def confounded():
    return graph([persistent()],[node('A',[['U',0]],[0,1]),node('Y',[['A',0],['U',0]],[0,1,1,0])]),{'f':[{}],'do0':[{'A':0}],'do1':[{'A':1}]}

def feedback(unknown=False):
    G,W=binary(unknown=unknown);G['nodes']=[node('X',[['X',1],['U',0]],[0,1,1,0])];return G,W

def path_control():
    a,x=independent_path_source('X',2,2,[0,'1/2','1/2',0]);return graph([a],[x],period=2),{'f':[{},{}]}

def constraints():return [dict(score=prob(0,'X'),target='1/2'),dict(score=prob(1,'Y'),target='1/2'),dict(score=S((1,ev(0,'X',1)+ev(1,'Y',1))),target=0)]
def different():return S((1,ev(0,'X',0)+ev(1,'X',1)),(1,ev(0,'X',1)+ev(1,'X',0)))
def jobs():
    B,W=binary(unknown=True);F,FW=feedback(True);G,V=two_sources();U,VU=two_sources(True);C,CW=confounded();A,AW=path_control();J=mean(S((1,ev(0,'X',1)+ev(1,'X',0))));s=prob(0,'X');cross=S((1,ev(0,'X',1)+ev(1,'Y',1)));cs=constraints();P=dict(kind='conditional',score=prob(1,'Y',1,'do0'),evidence=ev(0,'A',1),minimum_evidence='1/2');ci=dict(independence=dict(left=ev(0,'X',1),right=ev(1,'Y',1),given=ev(1,'Z',0)),target=0)
    R,x=dynamic_response_node('X',2,[],[],'U',law=['1/4','3/4']);PG=graph([R],[x]);PW={'f':[{}]};LG,LW=confounded();LW={'f':[{'A':{'parents':[['Y',1]],'table':[1,0]}}]};ci2=dynamic_independence_constraints(G,V,2,[[0,'f','X']],[[1,'f','Y']]);
    return {
      'dynamic-causal/response-map':dynamic_causal_evaluate(PG,PW,2,mean(prob(1,'X'))),
      'dynamic-causal/lag-policy':dynamic_causal_evaluate(LG,LW,2,mean(prob(1,'A'))),
      'dynamic-causal/CI-all-cells':dynamic_causal_audit(G,V,2,ci2),
      'dynamic-causal/average-parity-CVaR':dynamic_causal_global_average(F,FW,[s],criterion='limit_cvar'),
      'dynamic-causal/conditional-unknown':dynamic_causal_bounds(B,W,2,dict(kind='conditional',score=prob(1,'X'),evidence=ev(0,'X',1),minimum_evidence='1/2'),depth=4),
      'dynamic-causal/reused-parameter-coarse':dynamic_causal_bounds(B,W,2,J,depth=0),
      'dynamic-causal/reused-parameter-exact':dynamic_causal_bounds(B,W,2,J,depth=1),
      'dynamic-causal/alternating-path':dynamic_causal_evaluate(A,AW,2,mean(different())),
      'dynamic-causal/iid-switch':dynamic_causal_evaluate(*binary(),2,mean(different())),
      'dynamic-causal/persistent-switch':dynamic_causal_evaluate(*binary('persistent'),2,mean(different())),
      'dynamic-causal/alternating-switch':dynamic_causal_evaluate(*binary('alternating'),2,mean(different())),
      'dynamic-causal/independent-joint':dynamic_causal_bounds(G,V,2,mean(cross)),
      'dynamic-causal/relaxed-joint':dynamic_causal_coupling(G,V,2,cross),
      'dynamic-causal/collective-profile':dynamic_causal_profile(U,VU,2,cs,depth=8),
      'dynamic-causal/infeasible-fixed':dynamic_causal_bounds(G,V,2,mean(cross),constraints=[dict(score=cross,target=0)]),
      'dynamic-causal/conditional-cross-world':dynamic_causal_evaluate(C,CW,2,P),
      'dynamic-causal/marginal-cross-world':dynamic_causal_evaluate(C,CW,2,mean(prob(1,'Y',1,'do0'))),
      'dynamic-causal/interventional-effect':dynamic_causal_evaluate(C,CW,2,mean(S((1,ev(1,'Y',1,'do1')),(-1,ev(1,'Y',1,'do0'))))),
      'dynamic-causal/collider':dynamic_causal_audit(G,V,2,[ci]),
      'dynamic-causal/separation-independent':dynamic_causal_separation(G,V,2,[[0,'f','X']],[[1,'f','Y']]),
      'dynamic-causal/separation-collider':dynamic_causal_separation(G,V,2,[[0,'f','X']],[[1,'f','Y']],[[1,'f','Z']]),
      'dynamic-causal/separation-iid':dynamic_causal_separation(*binary(),2,[[0,'f','X']],[[1,'f','X']]),
      'dynamic-causal/separation-persistent':dynamic_causal_separation(*binary('persistent'),2,[[0,'f','X']],[[1,'f','X']]),
      'dynamic-causal/separation-do':dynamic_causal_separation(C,CW,2,[[0,'do0','A']],[[1,'f','Y']]),
      'dynamic-causal/game':dynamic_causal_game(B,W,1,[s,prob(0,'X',0)],depth=1),
      'dynamic-causal/discounted':dynamic_causal_discounted(*binary(),4,s,discount='1/2'),
      'dynamic-causal/discounted-cvar':dynamic_causal_discounted(*binary('persistent'),4,s,discount='1/2',risk='cvar',alpha='1/2'),
      'dynamic-causal/fixed-persistent':dynamic_causal_fixed(*binary('persistent'),[s],discount='1/2'),
      'dynamic-causal/fixed-iid':dynamic_causal_fixed(*binary(),[s]),
      'dynamic-causal/fixed-alternating':dynamic_causal_fixed(*binary('alternating'),[s]),
      'dynamic-causal/average-parity':dynamic_causal_global_average(F,FW,[s]),
      'dynamic-causal/average-iid':dynamic_causal_global_average(B,W,[s]),
      'dynamic-causal/fixed-difference':dynamic_causal_fixed(C,CW,[prob(0,'Y',1,'do1'),prob(0,'Y',1,'do0')],criterion='difference'),
    }
