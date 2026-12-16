"""Abstract controls with known polynomial and robust values."""
from fractions import Fraction as Q
from itertools import product
from .algebraic import polynomial_bound,algebraic_robust
from .multidimensional_benchmark import term as t,event,models
from .nonrectangular_benchmark import chain,interior_cost

def polynomial_models():
    eq=[t((0,1),1),t((2,0),-1)]
    line=[t((0,0),1),t((1,0),-1),t((0,1),-1)]
    # Non-diagonally-dominant rank-one Gram with a nontrivial nullspace.
    dense=[t((0,0),'1/4'),t((2,0),-1),t((1,1),4),t((0,2),-4)]
    return {
        'parabolic-ideal':dict(polynomial=eq,dimension=2,equalities=[eq],seeds=[[0,0]],splits=0),
        'triangle':dict(polynomial=[t((1,1),1)],dimension=2,constraints=[line],seeds=[['1/2','1/2']],splits=0),
        'line-variety':dict(polynomial=[t((1,1),1)],dimension=2,equalities=[line],seeds=[['1/2','1/2']],splits=0),
        'dense-gram':dict(polynomial=dense,dimension=2,seeds=[['1/2','1/4']],splits=0,order=1),
        'quartic-square':dict(polynomial=[t((0,0),'1/4'),t((4,0),-1),t((2,2),2),t((0,4),-1)],dimension=2,seeds=[['1/2','1/2']],splits=0),
        'disconnected':dict(polynomial=[t((1,0),1),t((2,0),-1)],dimension=2,constraints=[[t((2,0),1),t((1,0),-1),t((0,0),'3/16')]],seeds=[['1/4',0]],splits=0),
        'irrational-maximum':dict(polynomial=[t((1,),1),t((3,),-1)],dimension=1,seeds=[['1/2']],splits=12),
        'three-parameters':dict(polynomial=[t((0,0,0),'1/4'),t((2,0,0),-1),t((0,2,0),-4),t((0,0,2),-9),t((1,1,0),4),t((1,0,1),6),t((0,1,1),-12)],dimension=3,seeds=[[0,0,0]],splits=0,order=1),
    }

def robust_models():
    V=list(product((0,1),repeat=2));base=dict(trees=[event(x,y,'product') for x,y in V],degrees=[1,1],g=[[0],[1]],initial=[[1,0]],profile=False,splits=0,seeds=[['1/2','1/2']]);line=[t((0,0),1),t((1,0),-1),t((0,1),-1)]
    # p=xy on x+y=1; all kernel probabilities are valid on full box.
    D={'line':base|dict(equalities=[line]),'triangle':base|dict(constraints=[line]),'vector-line':base|dict(equalities=[line],g=[[0,0],[1,1]])}
    # y=x(1-x): evaluate y directly, certify the maximum by ideal+square.
    eq=[t((0,1),1),t((1,0),-1),t((2,0),1)];trees=[chain([[[1-y,y],[1-y,y]]]) for x,y in V]
    D['parabola']=base|dict(trees=trees,equalities=[eq],seeds=[['1/2','1/4']])
    D['budget-tight']=base|dict(trees=[interior_cost(x) for x,y in V],expected_budget='1/4')
    D['budget-infeasible']=D['budget-tight']|dict(expected_budget='1/8')
    # Signed kernel p=y-x² identically zero on equality, q=1-p.
    e=[t((0,1),1),t((2,0),-1)];comp=[t((0,0),1),t((0,1),-1),t((2,0),1)]
    proof0=dict(polynomial=e,terms=dict(gram=[],ideal=[dict(equality=0,multiplier=[t((0,0),1)])]))
    proof1=dict(polynomial=comp,terms=dict(gram=[dict(basis=[[0,0]],matrix=[[1]],factors=[])],ideal=[dict(equality=0,multiplier=[t((0,0),-1)])]))
    D['signed-ideal-kernel']=base|dict(trees=[chain([[[1,0],[1,0]]]),chain([[[0,1],[0,1]]])],degrees=[2,1],parameter_weights=[comp,e],probability_proofs=[proof0,proof1],equalities=[e],seeds=[[0,0]])
    return D

def jobs():
    return {'algebraic/poly-'+k:polynomial_bound(**v) for k,v in polynomial_models().items()}|{'algebraic/robust-'+k:algebraic_robust(**v) for k,v in robust_models().items()}
