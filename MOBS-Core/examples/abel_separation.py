"""Exact finite evaluations for the analytic nonuniform counterexample."""
from fractions import Fraction as Q
from mobs.asymptotic_benchmark import slow_segment
from mobs.asymptotic import robust_average
from mobs.asymptotic_contract import prepare_average
from mobs.robust_infinite_contract import mix
from mobs.verify_infinite import tail_values
from mobs.verify import verify_job

spec,_,_,_,C=prepare_average(**slow_segment());A,B=spec['models'];T=C[0]
print('Pointwise average bounds:',verify_job(robust_average(**slow_segment()))['bounds'])
for b in (Q(2,3),Q(3,4),Q(9,10),Q(99,100)):
    t=(1-b)/b;v=(1-b)*tail_values(mix(A,B,t),spec['g'],spec['s'],b,0,[T])[0][0]
    assert v==Q(1,4);print('beta, witness theta, normalized loss:',b,t,v)
for Tn in (10,50,100,500):
    t=Q(1,Tn);v=sum(j*t*(1-t)**(j-1) for j in range(1,Tn))/Tn
    print('T, mean at theta=1/T:',Tn,format(float(v),'.9f'))
