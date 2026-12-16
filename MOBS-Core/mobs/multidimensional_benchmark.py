from fractions import Fraction as Q
from itertools import product
from .multidimensional import multidimensional_robust as solve
from .nonrectangular_benchmark import chain,interior_cost,interior
from .conditional_benchmark import reveal,correlated
from .dynamic_benchmark import leaf

def term(p,c):return dict(powers=list(p),coefficient=c)
def event(x,y,mode='quartic'):
    start=lambda t:[[1-t,t],[1-t,t]]
    survive=lambda t:[[1,0],[1-t,t]]
    if mode=='product':return chain([start(x),survive(y)])
    return chain([start(x),survive(1-x),survive(y),survive(1-y)])

def models():
    vertices=list(product((0,1),repeat=2));base=dict(degrees=[1,1],g=[[0],[1]],initial=[[1,0]],seeds=[[0,0]],profile=False,splits=32)
    quad=base|dict(trees=[event(x,y) for x,y in vertices]);pr=base|dict(trees=[event(x,y,'product') for x,y in vertices]);triangle=[term((0,0),1),term((1,0),-1),term((0,1),-1)]
    # Disconnected interval union in x: (x-1/4)(x-3/4)>=0, y free.
    disconnected=[term((2,0),1),term((1,0),-1),term((0,0),'3/16')]
    eq=[term((1,0),1),term((0,1),-1)]
    nonlinear=[term((1,0),-1),term((0,2),1),term((0,0),'1/4')]
    polynomial=[term((1,1),4),term((2,1),-4)]
    comp=[term((0,0),1),term((1,1),-4),term((2,1),4)]
    return {
        'interior-quartic':quad,
        'interrupted-master':quad|dict(rounds=1),
        'interior-vector':quad|dict(g=[[0,0],[1,1]]),
        'triangle-domain':pr|dict(constraints=[triangle],splits=96),
        'disconnected-domain':quad|dict(constraints=[disconnected],splits=96),
        'diagonal-equality':pr|dict(constraints=[eq,[term(t['powers'],-t['coefficient']) for t in eq]],splits=64),
        'curved-domain':pr|dict(constraints=[nonlinear],splits=64),
        'polynomial-weights':base|dict(trees=[reveal(0),reveal(Q(1,4))],initial=None,degrees=[2,1],parameter_weights=[comp,polynomial],seeds=[[0,0]],profile=True),
        'cubic-control':base|dict(degrees=[2,1],trees=[event(Q(x,2),y,'product') for x,y in product(range(3),range(2))]),
        'cost-infeasible':base|dict(trees=[interior_cost(x) for x,y in vertices],expected_budget='1/8'),
        'cost-tight':base|dict(trees=[interior_cost(x) for x,y in vertices],expected_budget='1/4'),
        'one-dimensional':base|dict(degrees=[1],trees=[interior(0),interior(1)],seeds=[[0]]),
        'structural':base|dict(trees=[reveal(Q(x+y,8)) for x,y in vertices],path_budget=0),
        'three-dimensional':base|dict(degrees=[1,1,1],trees=[chain([[[1-x,x],[1-x,x]],[[1,0],[1-y,y]],[[1,0],[1-z,z]]]) for x,y,z in product((0,1),repeat=3)],seeds=[[0,0,0]]),
    }

def jobs():
    from .smooth import smooth_robust
    from .l2 import l2_robust
    from .robust_cardinal import robust_cardinal_law
    M=models();J={'multidimensional/'+k:solve(**v) for k,v in M.items()}
    m=M['interior-quartic'];b={k:v for k,v in m.items() if k not in ('degrees','seeds')};b.update(ambiguity='multidimensional',multi={k:m[k] for k in ('degrees','seeds')},box=[[0,1]],resolution=2,refinement_rounds=2)
    J['multidimensional/smooth']=smooth_robust(**b);J['multidimensional/l2']=l2_robust(**b)
    J['multidimensional/cardinal']=robust_cardinal_law(dict(kind='multidimensional_robust',**M['polynomial-weights']))
    # Four parameters, each governing one survival event, tested with one seed.
    V=list(product((0,1),repeat=4));trees=[chain([[[1-v[0],v[0]],[1-v[0],v[0]]]]+[[[1,0],[1-t,t]] for t in v[1:]]) for v in V]
    J['multidimensional/four-dimensional']=solve(trees=trees,g=[[0],[1]],degrees=[1]*4,initial=[[1,0]],seeds=[[0]*4],profile=False,splits=16)
    # Signed weights allowed by a constraint; w1=2x, w0=1-2x, and x<=1/2.
    g=[term((0,0),1),term((1,0),-2)];ends=[chain([[[1,0],[1,0]]]),chain([[[0,1],[0,1]]])]
    J['multidimensional/signed-mixing']=solve(trees=ends,g=[[0],[1]],degrees=[1,0],parameter_weights=[g,[term((1,0),2)]],constraints=[g],seeds=[[0,0]],profile=False)
    p=[term((2,0),1),term((1,1),-2),term((0,2),1)];c=[term((0,0),1)]+[term(t['powers'],-t['coefficient']) for t in p]
    # (x-y)^2 vanishes on the diagonal: naive Bernstein positivity may not close.
    proof=dict(polynomial=p,terms=[dict(weight=1,square=[term((1,0),1),term((0,1),-1)],factors=[])])
    # 1-(x-y)^2 = (1-x+y)(x+1-y), all four products nonnegative.
    proof2=dict(polynomial=c,terms=[dict(weight=1,square=[term((0,0),1)],factors=f) for f in ([1,0],[1,3],[2,0],[2,3])])
    # factors: x,1-x,y,1-y. (1-x+y)(1+x-y)=(1-x+y)(x+1-y).
    J['multidimensional/squared-kernel']=solve(trees=ends,g=[[0],[1]],degrees=[2,2],parameter_weights=[c,p],probability_proofs=[proof,proof2],seeds=[[0,0]],profile=False)
    return J
