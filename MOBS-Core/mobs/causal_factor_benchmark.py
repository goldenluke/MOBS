"""Abstract finite causal factor benchmarks."""
from .causal_factor import *
W={'obs':{}}
def source(n,law=None,size=2):return dict(name=n,size=size,law=law)
def node(n,p,t,size=2):return dict(name=n,size=size,parents=p,table=t)
def ev(**a):return event_score({'obs':a})
def target(s,v):return dict(score=s,target=v)
def mean(s):return dict(kind='mean',score=s)
def independent(fixed=False):
    f=['1/2','1/2'] if fixed else None;return dict(sources=[source('u',f),source('v',f)],nodes=[node('X',['u'],[0,1]),node('Y',['v'],[0,1])])
def incompatible():return [target(ev(X=1),'1/2'),target(ev(Y=1),'1/2'),target(ev(X=1,Y=1),0)]
def collider():
    g=independent(True);g['nodes'].append(node('Z',['X','Y'],[0,1,1,0]));return g

def treatment():
    u,Y=response_node('Y',2,['X'],[2],'response');g=dict(sources=[source('assignment',['1/2','1/2']),u],nodes=[node('X',['assignment'],[0,1]),Y]);w={'obs':{},'zero':{'X':0},'one':{'X':1}};cs=[target(ev(X=0,Y=1),'1/8'),target(ev(X=1,Y=1),'3/8')];return g,w,cs

def diff():return dict(terms=[dict(weight=1,event={'one':{'Y':1}}),dict(weight=-1,event={'zero':{'Y':1}})])
def benefit():return event_score({'one':{'Y':1},'zero':{'Y':0}})
def harm():return event_score({'one':{'Y':0},'zero':{'Y':1}})
def complement(s):return dict(constant=1,terms=[dict(weight=-t['weight'],event=t['event']) for t in s['terms']])
def jobs():
    G=independent();F=independent(True);C=collider();cs=incompatible();T,V,D=treatment();J=ev(X=1,Y=1);X=ev(X=1);Y=ev(Y=1);ci=independence_constraints(C,W,[['obs','X']],[['obs','Y']],[['obs','Z']]);uncond=independence_constraints(C,W,[['obs','X']],[['obs','Y']]);shared=dict(sources=[source('u',['1/2','1/2'])],nodes=[node('X',['u'],[0,1]),node('Y',['u'],[0,1])]);S=dict(terms=[dict(weight=1,event={'obs':{'X':1,'Y':0}}),dict(weight=1,event={'obs':{'X':0,'Y':1}})])
    return {
      'causal-factor/independent-fixed':causal_factor_bounds(F,W,mean(J)),
      'causal-factor/independent-free':causal_factor_bounds(G,W,mean(J)),
      'causal-factor/independent-hard':causal_factor_bounds(G,W,mean(J),cs[:2],depth=10),
      'causal-factor/audit-coarse':causal_factor_audit(G,W,cs,depth=2),
      'causal-factor/audit-refined':causal_factor_audit(G,W,cs,depth=11),
      'causal-factor/profile':causal_factor_profile(G,W,cs,depth=10),
      'causal-factor/joint-relaxation':causal_factor_relaxation(G,W,cs),
      'causal-factor/fixed-incompatibility':causal_factor_audit(F,W,[target(J,0)]),
      'causal-factor/fixed-joint-relaxation':causal_factor_relaxation(F,W,[target(J,0)]),
      'causal-factor/infeasible-hard':causal_factor_bounds(F,W,mean(J),[target(J,0)]),
      'causal-factor/conditional':causal_factor_bounds(F,W,dict(kind='conditional',score=Y,evidence={'obs':{'X':1}},minimum_evidence='1/2')),
      'causal-factor/zero-evidence':causal_factor_bounds(F,W,dict(kind='conditional',score=Y,evidence={'obs':{'X':1}},minimum_evidence='3/4')),
      'causal-factor/collider-unconditional':causal_factor_audit(C,W,uncond),
      'causal-factor/collider-conditioned':causal_factor_audit(C,W,ci),
      'causal-factor/separation':causal_factor_separation(C,W,[['obs','X']],[['obs','Y']]),
      'causal-factor/collider-open':causal_factor_separation(C,W,[['obs','X']],[['obs','Y']],[['obs','Z']]),
      'causal-factor/shared-latent':causal_factor_separation(shared,W,[['obs','X']],[['obs','Y']]),
      'causal-factor/intervention-cut':causal_factor_separation(shared,{'obs':{},'do':{'X':0}},[['do','X']],[['obs','Y']]),
      'causal-factor/cross-world-shared':causal_factor_separation(T,V,[['zero','Y']],[['one','Y']]),
      'causal-factor/ate':causal_factor_linear(T,V,diff(),D),
      'causal-factor/benefit':causal_factor_linear(T,V,benefit(),D),
      'causal-factor/harm':causal_factor_linear(T,V,harm(),D),
      'causal-factor/convexified':causal_factor_linear(G,W,J,cs[:2]),
      'causal-factor/cvar':causal_factor_bounds(F,W,dict(kind='cvar',score=S,alpha='3/4')),
      'causal-factor/conditional-cross-world':causal_factor_bounds(T,V,dict(kind='conditional',score=event_score({'one':{'Y':1}}),evidence={'zero':{'Y':0}},minimum_evidence='1/4'),depth=4),
      'causal-factor/game':causal_factor_game(G,W,[X,complement(X)],depth=0),
      'causal-factor/game-constrained':causal_factor_game(G,W,[X,Y],constraints=[target(J,'1/4')],depth=8),
      'causal-factor/evaluate':causal_factor_evaluate(G,W,mean(J),[['1/4','3/4'],['2/3','1/3']]),
    }
