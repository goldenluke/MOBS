"""Command line for the generic core and reference benchmarks."""
from pathlib import Path
from fractions import Fraction as Q
import argparse,itertools,json,platform,time
from .protocol import canonical,json_read,load_local,sha,need
from .verify import verify_file,verify_job

def publish(out,jobs,metadata):
    out=Path(out);need(not out.exists(),'output already exists');report={k:verify_job(v) for k,v in jobs.items()};doc=dict(schema='mobs-1.0',metadata=metadata,jobs=jobs,report=report);out.write_text(canonical(doc)+'\n',encoding='utf-8');verified=verify_file(out);print(canonical({k:v for k,v in verified.items() if k!='report'}));return verified

def benchmark(out):
    from .engine import audit,capacity,sampling,catalog,screen
    from .scenarios import MODULES,scenario,kernel
    import numpy,scipy
    t=time.perf_counter();jobs={}
    for n in (3,5,6):
        K=[[Q(1,n-1)]*(n-1)]+[[Q(int(i==j)) for j in range(n-1)] for i in range(n-1)];jobs[f'math/star-{n}']=audit(K,[0]+[1]*(n-1),mode='full',threshold=Q(1,4))
    # two fixed functions and phase swap, 4 groups with 2 internal states in an abstract finite model
    patterns=list(itertools.product(range(2),repeat=2));P=[]
    for phase in range(2):
        K=[]
        for a,b in patterns:
            idx=2*(2*a+(b^phase));row=[Q(0)]*8;row[idx]=Q(3-2*phase,4);row[idx+1]=1-row[idx];K.append(row)
        P.append(K)
    E={f'group-{b}':[[Q(int(j==i//2)) for j in range(4)] for i in range(8)] for b in [2]};E['identity-3']=[[Q(int(i==j)) for j in range(8)] for i in range(8)];E['one-state']=[[Q(1)] for i in range(8)];E['first-function']=[[Q(int(j==i//4)) for j in range(2)] for i in range(8)];jobs['capacity/binary-functions']=capacity(P,[[a for a,b in patterns],[b for a,b in patterns]],E,alpha=0,beta=0)
    # Abstract rational kernel families, with disjoint parameter grids.
    for m in MODULES:
        S={sp:[scenario(m,j,sp) for j in range(4)] for sp in ('development','test')};spec={sp:{rep:(kernel(rows,rep),[r['g'] for r in rows],[r['s'] for r in rows]) for rep in ('coarse','auxiliary')} for sp,rows in S.items()};jobs['catalog/'+m]=catalog(spec['development'],spec['test']);rows=S['test'];jobs['profile/'+m]=audit(kernel(rows,'joint'),[r['g'] for r in rows],[r['s'] for r in rows],mode='full')
    # Finite representation catalog: a deterministic identity and progressively coarsened channels.
    base=[[Q(int(i==j)) for j in range(6)] for i in range(6)];from .common import encode
    candidates={}
    for j in range(1,7):
        E=[[Q(int(h==i%j)) for h in range(j)] for i in range(6)];candidates[f'states-{j}']=encode(base,E)
    # Reverse order ensures an exact zero incumbent first; a trivial positive control for screening.
    jobs['math/screen-control']=screen(dict(reversed(list(candidates.items()))),list(range(6)))
    # Same pairwise risk (1/3), different global risks (1/3 versus 1/2).
    jobs['discordance/pair-controlled']=audit([[1],[1],[1]],[0,Q(1,3),Q(2,3)],mode='full',threshold=Q(2,5))
    jobs['discordance/collective-star']=audit([[Q(1,2),Q(1,2)],[1,0],[0,1]],[0,1,1],mode='full',threshold=Q(2,5))
    jobs['statistics/fixed-target']=sampling([[900,100,0],[400,500,100],[0,300,700]],[0,Q(1,2),1],mode='full',threshold=Q(1,4))
    # Two canonical binary channels; exact known values checked by test suite.
    for e in (Q(1,16),Q(1,8),Q(1,4)):
        jobs[f'channels/BSC-{e}']=audit([[1-e,e],[e,1-e]],[0,1]);jobs[f'channels/BEC-{e}']=audit([[1-2*e,0,2*e],[0,1-2*e,2*e]],[0,1])
    from .experiments import repeated,robust,allocation
    jobs['acquisition/repeated-exact']=repeated([[Q(3,4),Q(1,4)],[Q(1,2),Q(1,2)],[Q(1,4),Q(3,4)]],[0,Q(1,2),1],draws=[1,2,3,4,5],threshold=Q(1,4))
    C=[[980,20],[80,20],[5000,5000]];K=[[Q(x,sum(c)) for x in c] for c in C]
    jobs['acquisition/repeated-uncertain']=repeated(K,[0,Q(1,2),1],[1,8,1],draws=[1,2,3,4],counts=C,threshold=Q(1,4))
    jobs['robustness/heterogeneous']=robust([[1,0],[1,0],[0,1]],[0,1,2],[1,1,10],radii=[Q(1,100),Q(1,100),Q(1,2)],threshold=Q(2,5))
    jobs['design/weighted-allocation']=allocation([0,Q(1,2),1],[1,4,2],m=4,budget=3000)
    from .vector import audit as vector_audit,hypergraph
    for r,n in [(1,4),(2,5),(3,5),(4,6)]:
        E=[(T,1) for T in itertools.combinations(range(n),r+1)]
        jobs[f'vector/extremal-{r}']=hypergraph(n,r,E)
    jobs['vector/weighted-hypergraph']=hypergraph(5,2,[((0,1,2),2),((0,2,3),3),((1,3,4),1),((0,3,4),Q(1,2))],[1,2,1,3,2])
    K=[[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)],[Q(1,2),Q(1,2)],[1,0]];g=[[0,0],[1,2],[2,0],[1,1]]
    for norm in ['l1','linf','polyhedral']:
        jobs['vector/norm-'+norm]=vector_audit(K,g,[1,2,1,1],norm=norm,directions=[[1,0],[0,1],[1,1]] if norm=='polyhedral' else None)
    jobs['vector/translated-hinge']=vector_audit(K,g,facets=[[[[1,0],0],[[-1,0],0],[[0,1],'-1/2'],[[0,-1],'-1/2'],[[0,0],0]]]*4)
    from random import Random
    rng=Random(1200)
    for r in (2,3,4):
        K=[]
        for i in range(4):
            w=[rng.randint(1,5) for _ in range(3)];K.append([Q(x,sum(w)) for x in w])
        g=[[rng.randint(-3,4) for _ in range(r)] for i in range(4)]
        jobs[f'vector/random-linf-{r}']=vector_audit(K,g,[1,2,3,1],norm='linf')
    from .combinatorial_benchmark import jobs as combinatorial_jobs
    jobs.update(combinatorial_jobs())
    from .global_benchmark import jobs as global_jobs
    jobs.update(global_jobs())
    from .topology_benchmark import jobs as topology_jobs
    jobs.update(topology_jobs())
    from .adaptive_benchmark import jobs as adaptive_jobs
    jobs.update(adaptive_jobs())
    from .dynamic_benchmark import jobs as dynamic_jobs
    jobs.update(dynamic_jobs())
    from .infinite_benchmark import jobs as infinite_jobs
    jobs.update(infinite_jobs())
    from .expected_benchmark import jobs as expected_jobs
    jobs.update(expected_jobs())
    from .profile_benchmark import jobs as profile_jobs
    jobs.update(profile_jobs())
    from .cardinal_benchmark import jobs as law_jobs
    jobs.update(law_jobs())
    from .vector_adaptive_benchmark import jobs as va_jobs
    jobs.update(va_jobs())
    from .conditional_benchmark import jobs as cond_jobs
    jobs.update(cond_jobs())
    from .sparse_benchmark import jobs as sparse_jobs
    jobs.update(sparse_jobs())
    from .nonrectangular_benchmark import jobs as nr_jobs
    jobs.update(nr_jobs())
    from .robust_infinite_benchmark import jobs as ri_jobs
    jobs.update(ri_jobs())
    from .learning_benchmark import jobs as learning_jobs
    jobs.update(learning_jobs())
    from .divergence_benchmark import jobs as divergence_jobs
    jobs.update(divergence_jobs())
    from .robust_cardinal_benchmark import jobs as rc_jobs
    jobs.update(rc_jobs())
    from .smooth_benchmark import jobs as smooth_jobs
    jobs.update(smooth_jobs())
    from .l2_benchmark import jobs as l2_jobs
    jobs.update(l2_jobs())
    from .multidimensional_benchmark import jobs as multidimensional_jobs
    jobs.update(multidimensional_jobs())
    from .coupling_benchmark import jobs as coupling_jobs
    jobs.update(coupling_jobs())
    from .treewidth_benchmark import jobs as treewidth_jobs
    jobs.update(treewidth_jobs())
    from .algebraic_benchmark import jobs as algebraic_jobs
    jobs.update(algebraic_jobs())
    from .asymptotic_benchmark import jobs as asymptotic_jobs
    jobs.update(asymptotic_jobs())
    from .active_learning_benchmark import jobs as active_learning_jobs
    jobs.update(active_learning_jobs())
    from .continuous_exploration_benchmark import jobs as continuous_jobs
    jobs.update(continuous_jobs())
    from .pomdp_benchmark import jobs as pomdp_jobs
    jobs.update(pomdp_jobs())
    from .regret_benchmark import jobs as regret_jobs
    jobs.update(regret_jobs())
    from .nonstationary_benchmark import jobs as nonstationary_jobs
    jobs.update(nonstationary_jobs())
    from .change_detection_benchmark import jobs as change_detection_jobs
    jobs.update(change_detection_jobs())
    from .endogenous_benchmark import jobs as endogenous_jobs
    jobs.update(endogenous_jobs())
    from .temporal_pomdp_benchmark import jobs as temporal_pomdp_jobs
    jobs.update(temporal_pomdp_jobs())
    from .tail_regret_benchmark import jobs as tail_jobs
    jobs.update(tail_jobs())
    return publish(out,jobs,dict(protocol='abstract-reference-6.29',scope='synthetic only',python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,generation_seconds=time.perf_counter()-t))

def main():
    p=argparse.ArgumentParser();s=p.add_subparsers(dest='cmd',required=True)
    for name in ('benchmark','audit','counts','run'):
        a=s.add_parser(name);a.add_argument('--out',type=Path,required=True)
        if name!='benchmark':a.add_argument('source',type=Path)
        if name in ('audit','counts'):a.add_argument('--mode',choices=['global','pairs','full'],default='global');a.add_argument('--threshold',default='0')
    a=s.add_parser('verify');a.add_argument('source',type=Path);a.add_argument('--sha256');args=p.parse_args()
    if args.cmd=='verify':print(canonical(verify_file(args.source,args.sha256)));return
    if args.cmd=='benchmark':benchmark(args.out);return
    from . import engine
    if args.cmd in ('audit','counts'):
        before=sha(args.source);ids,labels,K,g,s=load_local(args.source,args.cmd);need(sha(args.source)==before,'source changed');publish(args.out,{'local':engine.audit(K,g,s,mode=args.mode,threshold=args.threshold)},dict(source=args.source.name,source_sha256=before,ids=ids,alphabet=labels,mode=args.cmd));return
    from .experiments import robust,repeated,allocation
    from .vector import audit as vector_audit,hypergraph
    from .combinatorial import optimize
    from .global_capacity import global_capacity
    from .topology import topology
    from .adaptive import adaptive
    from .dynamic import dynamic
    from .infinite import infinite
    from .expected import expected_cost,expected_discounted_cost
    from .adaptive_profile import adaptive_profile
    from .cardinal_law import cardinal_law
    from .conditional import conditional_robust
    from .sparse_profile import sparse_profile
    from .cover_profile import density_profile
    from .vector_adaptive import vector_adaptive_profile
    from .nonrectangular import nonrectangular_robust
    from .robust_infinite import robust_infinite
    from .learning import learn_kernel,learn_catalog
    from .divergence import divergence_robust
    from .robust_cardinal import robust_cardinal_law
    from .smooth import smooth_robust
    from .l2 import l2_robust
    from .multidimensional import multidimensional_robust
    from .coupling import optimal_witness_coupling
    from .sparse_robust import sparse_robust_profile
    from .treewidth_profile import treewidth_density_profile
    from .treewidth_transfer import treewidth_witness_profile,treewidth_vector_profile
    from .algebraic import algebraic_robust,polynomial_bound
    from .asymptotic import robust_average,asymptotic_profile
    from .infinite_cardinal import aggregate_policies
    from .active_learning import active_learn,exploration_design
    from .hidden_parametric import learn_hidden_parametric
    from .continuous_exploration import continuous_exploration
    from .continuous_design import continuous_experiment_design,fit_continuous_design
    from .pomdp import fit_pomdp,pomdp_model_analysis,pomdp_order_scan,pomdp_recovery
    from .regret import minimax_regret,discounted_regret
    from .regret_continuous import continuous_regret
    from .regret_bandit import symmetric_bandit_regret,continuous_symmetric_bandit,bandit_rate
    from .nonstationary import nonstationary_regret,nonstationary_filter,nonstationary_replan,drift_windows,nonstationary_blocks,perfect_tracking
    from .nonstationary_continuous import continuous_drift_regret
    from .change_detection import minimax_change_detection,exchangeable_change_detection
    from .change_nonparametric import conditional_split_test,permutation_change_scan,change_scan_power
    from .endogenous import endogenous_game,endogenous_profile,endogenous_lockin
    from .temporal_pomdp import fit_temporal_pomdp,temporal_pomdp_switch_scan,temporal_pomdp_recovery,temporal_pomdp_equivalence,temporal_pomdp_order_scan,temporal_bernoulli_rate
    from .tail_regret import tail_regret,quantile_regret,discounted_quantile_regret,nonstationary_tail_regret,regret_concentration,continuous_tail_regret
    doc=json_read(args.source);allowed={'tail_regret':tail_regret,'quantile_regret':quantile_regret,'discounted_quantile_regret':discounted_quantile_regret,'nonstationary_tail_regret':nonstationary_tail_regret,'regret_concentration':regret_concentration,'continuous_tail_regret':continuous_tail_regret,'temporal_pomdp_order_scan':temporal_pomdp_order_scan,'temporal_bernoulli_rate':temporal_bernoulli_rate,'fit_temporal_pomdp':fit_temporal_pomdp,'temporal_pomdp_switch_scan':temporal_pomdp_switch_scan,'temporal_pomdp_recovery':temporal_pomdp_recovery,'temporal_pomdp_equivalence':temporal_pomdp_equivalence,'endogenous_game':endogenous_game,'endogenous_profile':endogenous_profile,'endogenous_lockin':endogenous_lockin,'minimax_change_detection':minimax_change_detection,'exchangeable_change_detection':exchangeable_change_detection,'conditional_split_test':conditional_split_test,'permutation_change_scan':permutation_change_scan,'change_scan_power':change_scan_power,'continuous_drift_regret':continuous_drift_regret,'perfect_tracking':perfect_tracking,'nonstationary_regret':nonstationary_regret,'nonstationary_filter':nonstationary_filter,'nonstationary_replan':nonstationary_replan,'drift_windows':drift_windows,'nonstationary_blocks':nonstationary_blocks,'discounted_regret':discounted_regret,'minimax_regret':minimax_regret,'continuous_regret':continuous_regret,'symmetric_bandit_regret':symmetric_bandit_regret,'continuous_symmetric_bandit':continuous_symmetric_bandit,'bandit_regret_rate':bandit_rate,'pomdp_recovery':pomdp_recovery,'fit_pomdp':fit_pomdp,'pomdp_model_analysis':pomdp_model_analysis,'pomdp_order_scan':pomdp_order_scan,'continuous_exploration':continuous_exploration,'continuous_experiment_design':continuous_experiment_design,'fit_continuous_design':fit_continuous_design,'active_learn':active_learn,'exploration_design':exploration_design,'learn_hidden_parametric':learn_hidden_parametric,'aggregate_infinite_policies':aggregate_policies,'robust_average':robust_average,'asymptotic_profile':asymptotic_profile,'algebraic_robust':algebraic_robust,'polynomial_bound':polynomial_bound,'treewidth_witness_profile':treewidth_witness_profile,'treewidth_vector_profile':treewidth_vector_profile,'sparse_robust_profile':sparse_robust_profile,'treewidth_density_profile':treewidth_density_profile,'optimal_witness_coupling':optimal_witness_coupling,'multidimensional_robust':multidimensional_robust,'l2_robust':l2_robust,'smooth_robust':smooth_robust,'robust_cardinal_law':robust_cardinal_law,'divergence_robust':divergence_robust,'learn_kernel':learn_kernel,'learn_catalog':learn_catalog,'robust_infinite':robust_infinite,'nonrectangular_robust':nonrectangular_robust,'cover_density_profile':density_profile,'sparse_profile':sparse_profile,'conditional_robust':conditional_robust,'vector_adaptive_profile':vector_adaptive_profile,'cardinal_law':cardinal_law,'adaptive_profile':adaptive_profile,'expected_cost':expected_cost,'expected_discounted_cost':expected_discounted_cost,'infinite':infinite,'dynamic':dynamic,'adaptive':adaptive,'topology':topology,'global_capacity':global_capacity,'combinatorial':optimize,'vector':vector_audit,'hypergraph':hypergraph,'robust':robust,'repeated':repeated,'allocation':allocation,'audit':engine.audit,'temporal':engine.temporal,'capacity':engine.capacity,'sampling':engine.sampling,'catalog':engine.catalog,'screen':engine.screen};jobs={name:allowed[v['kind']](**{k:x for k,x in v.items() if k!='kind'}) for name,v in doc['jobs'].items()};publish(args.out,jobs,dict(source=args.source.name,source_sha256=sha(args.source)))
if __name__=='__main__':main()
