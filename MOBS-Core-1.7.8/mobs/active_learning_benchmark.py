"""Abstract synthetic controls of active learning and hidden-state inference."""
from fractions import Fraction as Q
from .active_learning import active_learn,exploration_design
from .hidden_parametric import learn_hidden_parametric
from .learning_benchmark import coin
from .infinite_benchmark import blind
from .robust_infinite_benchmark import calibrated


def branch_model(group,bit):
    # Phase 0 requires probe. Phase 1 permits the matching group experiment.
    # Every acquisition from phase 1 or an incorrect first acquisition ends in phase 2.
    A={}
    for a in ('probe','left','right'):
        O={o:[[0]*3 for _ in range(3)] for o in ('0','1','?')}
        for x in range(3):
            y=1 if x==0 and a=='probe' else 2
            o=str(group) if x==0 and a=='probe' else str(bit) if x==1 and a==('left' if group==0 else 'right') else '?'
            O[o][x][y]=1
        A[a]=dict(cost=1,outcomes=O)
    return A


def branch_catalog():return [branch_model(i,j) for i in range(2) for j in range(2)]


def split_catalog():
    A=[]
    for i,j in [(0,0),(0,1),(1,0),(1,1)]:
        A.append({a:dict(cost=1,outcomes={str(o):[[int(o==z)]] for o in range(2)}) for a,z in [('left',i),('right',j)]})
    return A


def hidden_signal(p):
    # Each transition refreshes a hidden bit with probability p of one; observation is noisy.
    O={str(o):[[ (p if y else 1-p)*(Q(3,4) if o==y else Q(1,4)) for y in range(2)] for x in range(2)] for o in range(2)}
    return {'a':dict(cost=0,outcomes=O)}


def jobs():
    out={};I=[Q(1,2)]*2;A=[coin(Q(3,4)),coin(Q(1,4))];C=[calibrated(0),calibrated(1)];B=branch_catalog();P=split_catalog();Z=[blind([[1,0],[0,1]]),blind([[0,1],[1,0]])]
    def active(name,models,initial,**kw):out['active-learning/'+name]=active_learn(models,initial,**kw)
    def design(name,models,initial,words,**kw):out['active-learning/'+name]=exploration_design(models,initial,words,**kw)
    def param(name,models,initial,degrees,**kw):out['active-learning/'+name]=learn_hidden_parametric(models,initial,degrees,**kw)
    active('no-data',A,I,horizon=0,profile=True);active('one-observation',A,I,horizon=1,compare_open_loop=True);active('three-observations',A,I,horizon=3,allow_stop=False);active('contextual',B,[1,0,0],horizon=2,allow_stop=False,compare_open_loop=True,profile=True);active('contextual-budget',B,[1,0,0],horizon=2,allow_stop=True,expected_budget=1);active('structural-infeasible',B,[1,0,0],horizon=2,allow_stop=False,path_budget=1);active('joint-one',C,I,g=[0,1],horizon=1,recovery_weight=1);active('joint-two',C,I,g=[0,1],horizon=2,recovery_weight=1);active('posterior-no-reset',Z,[1,0],g=[0,1],episodes=[[['a','*']]],horizon=0,recovery_weight=1,identification_weight=0);active('posterior-calibration',C,I,g=[0,1],episodes=[[['calibrate','0']]],horizon=1,recovery_weight=1);active('posterior-read',C,I,g=[0,1],episodes=[[['read','0']]],horizon=1,recovery_weight=1);active('observational-equivalence',Z,[1,0],horizon=2)
    design('single-coin-design',A,I,[['a']]);design('balanced-design',P,[1],[['left'],['right']]);design('two-step-design',P,[1],[['left'],['right'],['left','right']]);design('equivalence-design',Z,[1,0],[['a'],['a','a']]);design('contextual-fixed-design',B,[1,0,0],[['probe','left'],['probe','right']]);
    param('coin-mle-rational',[coin(0),coin(1)],I,[1],episodes=[[['a','0'],['a','1']]],splits=12);param('coin-mle-nondyadic',[coin(0),coin(1)],I,[1],episodes=[[['a','0'],['a','0'],['a','1']]],splits=32);param('coin-confidence',[coin(0),coin(1)],I,[1],episodes=[[['a','0']]*8],splits=64);param('hidden-noisy',[hidden_signal(0),hidden_signal(1)],I,[1],episodes=[[['a','1']]*3],splits=32);param('hidden-reset',[hidden_signal(0),hidden_signal(1)],I,[1],episodes=[[['a','1']],[['a','0']]],splits=24);param('two-parameters',[coin(Q(i+j,2)) for i in range(2) for j in range(2)],I,[1,1],episodes=[[['a','0'],['a','1']]],splits=24);param('confidence-planning',[hidden_signal(0),hidden_signal(1)],I,[1],episodes=[[['a','1']]*3],splits=8,plan=dict(g=[0,1],horizon=1,rounds=2))
    return out
