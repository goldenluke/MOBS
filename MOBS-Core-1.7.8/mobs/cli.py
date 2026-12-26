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
    from .cvar_benchmark import jobs as cvar_jobs
    jobs.update(cvar_jobs())
    from .endogenous_tail_benchmark import jobs as endogenous_tail_jobs
    jobs.update(endogenous_tail_jobs())
    from .counterfactual_benchmark import jobs as counterfactual_jobs
    jobs.update(counterfactual_jobs())
    from .undiscounted_benchmark import jobs as undiscounted_jobs
    jobs.update(undiscounted_jobs())
    from .controller_synthesis_benchmark import jobs as synthesis_jobs
    jobs.update(synthesis_jobs())
    from .nested_cvar_benchmark import jobs as nested_jobs
    jobs.update(nested_jobs())
    from .random_comparator_benchmark import jobs as comparator_jobs
    jobs.update(comparator_jobs())
    from .infinite_endogenous_benchmark import jobs as infinite_endogenous_jobs
    jobs.update(infinite_endogenous_jobs())
    from .unlimited_comparator_benchmark import jobs as unlimited_jobs
    jobs.update(unlimited_jobs())
    from .structural_multiworld_benchmark import jobs as structural_jobs
    jobs.update(structural_jobs())
    from .global_average_benchmark import jobs as global_average_jobs
    jobs.update(global_average_jobs())
    from .temporal_structural_benchmark import jobs as temporal_jobs
    jobs.update(temporal_jobs())
    from .causal_factor_benchmark import jobs as causal_factor_jobs
    jobs.update(causal_factor_jobs())
    from .joint_structural_benchmark import jobs as joint_jobs
    jobs.update(joint_jobs())
    from .reactive_history_benchmark import jobs as reactive_jobs
    jobs.update(reactive_jobs())
    from .joint_cvar_benchmark import jobs as joint_cvar_jobs
    jobs.update(joint_cvar_jobs())
    from .dynamic_causal_benchmark import jobs as dynamic_causal_jobs
    jobs.update(dynamic_causal_jobs())
    from .exact_real_benchmark import jobs as exact_real_jobs
    jobs.update(exact_real_jobs())
    from .automatic_algebraic_benchmark import jobs as automatic_algebraic_jobs
    jobs.update(automatic_algebraic_jobs())
    from .cad_benchmark import jobs as cad_jobs
    jobs.update(cad_jobs())
    from .infeasibility_benchmark import jobs as infeasibility_jobs
    jobs.update(infeasibility_jobs())
    from .polynomial_average_benchmark import jobs as polynomial_average_jobs
    jobs.update(polynomial_average_jobs())
    from .policy_parameter_benchmark import jobs as policy_parameter_jobs
    jobs.update(policy_parameter_jobs())
    from .rational_kernel_benchmark import jobs as rational_kernel_jobs
    jobs.update(rational_kernel_jobs())
    from .partial_cad_benchmark import jobs as partial_cad_jobs
    jobs.update(partial_cad_jobs())
    from .equational_cad_benchmark import jobs as ec_cad_jobs
    jobs.update(ec_cad_jobs())
    from .local_cad_benchmark import jobs as local_cad_jobs
    jobs.update(local_cad_jobs())
    from .adaptive_cad_benchmark import jobs as adaptive_cad_jobs
    jobs.update(adaptive_cad_jobs())
    from .learned_cad_benchmark import jobs as learned_cad_jobs
    jobs.update(learned_cad_jobs())
    from .contextual_cad_benchmark import jobs as contextual_cad_jobs
    jobs.update(contextual_cad_jobs())
    return publish(out,jobs,dict(protocol='abstract-reference-6.59',scope='synthetic only',python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,generation_seconds=time.perf_counter()-t))

def main():
    p=argparse.ArgumentParser();s=p.add_subparsers(dest='cmd',required=True)
    for name in ('benchmark','audit','counts','run'):
        a=s.add_parser(name);a.add_argument('--out',type=Path,required=True)
        if name!='benchmark':a.add_argument('source',type=Path)
        if name in ('audit','counts'):a.add_argument('--mode',choices=['global','pairs','full'],default='global');a.add_argument('--threshold',default='0')
    a=s.add_parser('internal-cad-routes');a.add_argument('source',type=Path);a.add_argument('--out',type=Path,required=True)
    a=s.add_parser('minimax-internal-cad');a.add_argument('source',type=Path);a.add_argument('--out',type=Path,required=True)
    a=s.add_parser('learned-internal-cad');a.add_argument('source',type=Path);a.add_argument('--out',type=Path,required=True)
    a=s.add_parser('internal-cad');a.add_argument('source',type=Path);a.add_argument('--out',type=Path,required=True)
    a=s.add_parser('selection');a.add_argument('source',type=Path);a.add_argument('--out',type=Path,required=True)
    for name in ('empirical-fit','empirical-evaluate','empirical-predict','empirical-verify-fit','empirical-counts'):
        a=s.add_parser(name);a.add_argument('source',type=Path)
        if name in ('empirical-evaluate','empirical-predict'):a.add_argument('rows',type=Path)
        if name!='empirical-verify-fit':a.add_argument('--out',type=Path,required=True)
    a=s.add_parser('verify');a.add_argument('source',type=Path);a.add_argument('--sha256');args=p.parse_args()
    if args.cmd.startswith('empirical-'):
        from .empirical import fit_empirical,evaluate_empirical,predict
        from .empirical_verify import verify_fit
        source=json_read(args.source)
        if args.cmd=='empirical-verify-fit':print(canonical(verify_fit(source)));return
        need(not args.out.exists(),'output already exists')
        if args.cmd=='empirical-counts':
            from .empirical_counts import empirical_count_job
            publish(args.out,{'empirical-counts':empirical_count_job(**source)},dict(source_sha256=sha(args.source)));return
        if args.cmd=='empirical-fit':
            result=fit_empirical(source['spec'],source['splits'])
        elif args.cmd=='empirical-predict':
            result=predict(source,json_read(args.rows))
        else:
            job=evaluate_empirical(source,json_read(args.rows))
            publish(args.out,{'empirical':job},dict(fit_sha256=sha(args.source),test_sha256=sha(args.rows)));return
        args.out.write_text(canonical(result)+'\n',encoding='utf-8');return
    if args.cmd=='verify':print(canonical(verify_file(args.source,args.sha256)));return
    if args.cmd=='benchmark':benchmark(args.out);return
    if args.cmd=='internal-cad-routes':
        from .internal_cad_routes import internal_cad_routes
        doc=json_read(args.source);jobs={name:internal_cad_routes(**v) for name,v in doc['jobs'].items()}
        publish(args.out,jobs,dict(source=args.source.name,source_sha256=sha(args.source)));return
    if args.cmd=='minimax-internal-cad':
        from .internal_cad_minimax import internal_cad_minimax
        doc=json_read(args.source);jobs={name:internal_cad_minimax(**v) for name,v in doc['jobs'].items()}
        publish(args.out,jobs,dict(source=args.source.name,source_sha256=sha(args.source)));return
    if args.cmd=='learned-internal-cad':
        from .internal_cad_learning import learned_internal_cad_eliminate
        doc=json_read(args.source);jobs={name:learned_internal_cad_eliminate(**v) for name,v in doc['jobs'].items()}
        publish(args.out,jobs,dict(source=args.source.name,source_sha256=sha(args.source)));return
    if args.cmd=='internal-cad':
        from .internal_cad_acquisition import internal_cad_eliminate
        doc=json_read(args.source);jobs={name:internal_cad_eliminate(**v) for name,v in doc['jobs'].items()}
        publish(args.out,jobs,dict(source=args.source.name,source_sha256=sha(args.source)));return
    if args.cmd=='selection':
        from .selection_obstruction import selection_job
        doc=json_read(args.source); jobs={name:selection_job(v['kind'],**{k:x for k,x in v.items() if k!='kind'}) for name,v in doc['jobs'].items()}
        publish(args.out,jobs,dict(source=args.source.name,source_sha256=sha(args.source)));return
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
    from .cvar import minimax_cvar,continuous_cvar,discounted_cvar,nonstationary_cvar
    from .endogenous_tail import endogenous_tail_regret,endogenous_quantile_regret,endogenous_tail_profile,endogenous_tail_lockin,endogenous_discounted_quantile,endogenous_discounted_tail
    from .endogenous_cvar import endogenous_cvar
    from .counterfactual import counterfactual_transport,counterfactual_process,counterfactual_regret,counterfactual_quantile,counterfactual_profile,counterfactual_cvar_transport
    from .undiscounted import nonstationary_anytime_regret,anytime_regret,anytime_quantile,undiscounted_controller,undiscounted_bandit,undiscounted_lockin,undiscounted_persistent
    from .controller_synthesis import synthesize_controller,synthesize_switching,synthesize_uniform,controller_memory_profile,controller_cardinal_profile
    from .nested_cvar import nested_cvar_tree,nested_cvar,nested_cvar_profile,nested_cvar_nonstationary,nested_cvar_mdp,nested_cvar_infinite,nested_cvar_average
    from .random_comparator import random_comparator_limit,random_comparator_quantile,random_comparator_discounted,random_comparator_uniform,random_comparator_synthesis,random_comparator_profile,random_comparator_cvar,random_comparator_crossing
    from .infinite_endogenous import infinite_endogenous_pair,infinite_endogenous_game,infinite_endogenous_quantile,infinite_endogenous_profile,infinite_endogenous_lockin,infinite_endogenous_enumerated
    from .unlimited_comparator import unlimited_oracle,unlimited_comparator_game,unlimited_comparator_profile,unlimited_comparator_quantile,unlimited_passive_pair,unlimited_passive_oracle,unlimited_binary_memory,unlimited_oscillation
    from .structural_multiworld import structural_audit,structural_profile,structural_bounds,structural_cvar,structural_fixed,structural_dynamic_bounds,structural_game,structural_global_discounted,structural_persistent_bounds,structural_endogenous
    from .global_average import structural_global_average,parametric_global_average
    from .temporal_structural import temporal_structural_prefix,temporal_structural_discounted,temporal_structural_cvar,temporal_structural_source,temporal_structural_average,temporal_structural_endogenous,temporal_structural_audit,temporal_structural_profile,temporal_structural_discounted_cvar,temporal_structural_crossing
    from .causal_factor import causal_factor_audit,causal_factor_bounds,causal_factor_profile,causal_factor_relaxation,causal_factor_game,causal_factor_evaluate,causal_factor_separation,causal_factor_linear
    from .joint_structural import joint_structural,joint_structural_discounted,joint_structural_reset_average,joint_structural_profile,joint_structural_average_bounds,joint_structural_reset_discounted
    from .reactive_history import reactive_history,reactive_discounted,reactive_block_average,reactive_reset_discounted,reactive_password,reactive_history_profile,reactive_markov,reactive_polytope,reactive_joint,reactive_joint_discounted,reactive_joint_reset,reactive_quantile,reactive_discounted_tail
    from .joint_cvar import joint_trajectory_cvar,joint_trajectory_discounted_cvar,joint_trajectory_average_cvar,joint_trajectory_cvar_profile
    from .dynamic_causal import dynamic_causal_evaluate,dynamic_causal_bounds,dynamic_causal_audit,dynamic_causal_profile,dynamic_causal_discounted,dynamic_causal_fixed,dynamic_causal_separation,dynamic_causal_game,dynamic_causal_coupling,dynamic_causal_global_average
    from .exact_real import exact_real_decision,exact_real_optimize,exact_real_interval,exact_real_profile,exact_dynamic_causal,exact_dynamic_game,exact_real_isolate,exact_dynamic_profile
    from .automatic_algebraic import automatic_algebraic_optimum,automatic_quantified_optimum,automatic_algebraic_range,automatic_dynamic_causal,automatic_dynamic_game,automatic_dynamic_profile
    from .cad import cad_eliminate,cad_optimize,cad_quantified_optimum,cad_profile,cad_dynamic_causal,cad_dynamic_game
    from .infeasibility import infeasibility_certificate,infeasibility_bound,infeasibility_profile,infeasibility_dynamic
    from .polynomial_average import polynomial_average,polynomial_average_fixed,polynomial_dynamic_average
    from .policy_parameter import policy_parameter_average,fsc_parameter_average,policy_parameter_profile,policy_parameter_guarantee,policy_parameter_fixed
    from .rational_kernel import rational_kernel_average,rational_kernel_discounted,rational_kernel_fixed,rational_kernel_synthesis,rational_kernel_guarantee
    from .partial_cad import partial_cad_eliminate,partial_cad_optimize,partial_cad_quantified_optimum,partial_cad_profile
    from .equational_cad import equational_cad_eliminate,equational_cad_optimize,equational_cad_quantified_optimum,equational_cad_profile
    from .local_cad import local_cad_eliminate,local_cad_optimize,local_cad_quantified_optimum,local_cad_profile,local_cad_fiber
    from .adaptive_cad import adaptive_cad_eliminate,adaptive_cad_optimize,adaptive_cad_quantified_optimum,adaptive_cad_profile
    from .learned_cad import learned_cad_eliminate,learned_cad_optimize,learned_cad_quantified_optimum,learned_cad_profile
    from .contextual_cad import contextual_cad_eliminate,contextual_cad_optimize,contextual_cad_quantified_optimum,contextual_cad_profile
    doc=json_read(args.source);allowed={'contextual_cad_eliminate':contextual_cad_eliminate,'contextual_cad_optimize':contextual_cad_optimize,'contextual_cad_quantified_optimum':contextual_cad_quantified_optimum,'contextual_cad_profile':contextual_cad_profile,'learned_cad_eliminate':learned_cad_eliminate,'learned_cad_optimize':learned_cad_optimize,'learned_cad_quantified_optimum':learned_cad_quantified_optimum,'learned_cad_profile':learned_cad_profile,'adaptive_cad_eliminate':adaptive_cad_eliminate,'adaptive_cad_optimize':adaptive_cad_optimize,'adaptive_cad_quantified_optimum':adaptive_cad_quantified_optimum,'adaptive_cad_profile':adaptive_cad_profile,'local_cad_eliminate':local_cad_eliminate,'local_cad_optimize':local_cad_optimize,'local_cad_quantified_optimum':local_cad_quantified_optimum,'local_cad_profile':local_cad_profile,'local_cad_fiber':local_cad_fiber,'equational_cad_eliminate':equational_cad_eliminate,'equational_cad_optimize':equational_cad_optimize,'equational_cad_quantified_optimum':equational_cad_quantified_optimum,'equational_cad_profile':equational_cad_profile,'partial_cad_eliminate':partial_cad_eliminate,'partial_cad_optimize':partial_cad_optimize,'partial_cad_quantified_optimum':partial_cad_quantified_optimum,'partial_cad_profile':partial_cad_profile,'rational_kernel_average':rational_kernel_average,'rational_kernel_discounted':rational_kernel_discounted,'rational_kernel_fixed':rational_kernel_fixed,'rational_kernel_synthesis':rational_kernel_synthesis,'rational_kernel_guarantee':rational_kernel_guarantee,'policy_parameter_guarantee':policy_parameter_guarantee,'policy_parameter_fixed':policy_parameter_fixed,'policy_parameter_average':policy_parameter_average,'fsc_parameter_average':fsc_parameter_average,'policy_parameter_profile':policy_parameter_profile,'polynomial_average':polynomial_average,'polynomial_average_fixed':polynomial_average_fixed,'polynomial_dynamic_average':polynomial_dynamic_average,'infeasibility_certificate':infeasibility_certificate,'infeasibility_bound':infeasibility_bound,'infeasibility_profile':infeasibility_profile,'infeasibility_dynamic':infeasibility_dynamic,'cad_eliminate':cad_eliminate,'cad_optimize':cad_optimize,'cad_quantified_optimum':cad_quantified_optimum,'cad_profile':cad_profile,'cad_dynamic_causal':cad_dynamic_causal,'cad_dynamic_game':cad_dynamic_game,'automatic_algebraic_optimum':automatic_algebraic_optimum,'automatic_quantified_optimum':automatic_quantified_optimum,'automatic_algebraic_range':automatic_algebraic_range,'automatic_dynamic_causal':automatic_dynamic_causal,'automatic_dynamic_game':automatic_dynamic_game,'automatic_dynamic_profile':automatic_dynamic_profile,'exact_dynamic_profile':exact_dynamic_profile,'exact_real_isolate':exact_real_isolate,'exact_real_decision':exact_real_decision,'exact_real_optimize':exact_real_optimize,'exact_real_interval':exact_real_interval,'exact_real_profile':exact_real_profile,'exact_dynamic_causal':exact_dynamic_causal,'exact_dynamic_game':exact_dynamic_game,'dynamic_causal_coupling':dynamic_causal_coupling,'dynamic_causal_global_average':dynamic_causal_global_average,'dynamic_causal_evaluate':dynamic_causal_evaluate,'dynamic_causal_bounds':dynamic_causal_bounds,'dynamic_causal_audit':dynamic_causal_audit,'dynamic_causal_profile':dynamic_causal_profile,'dynamic_causal_discounted':dynamic_causal_discounted,'dynamic_causal_fixed':dynamic_causal_fixed,'dynamic_causal_separation':dynamic_causal_separation,'dynamic_causal_game':dynamic_causal_game,'joint_trajectory_cvar':joint_trajectory_cvar,'joint_trajectory_discounted_cvar':joint_trajectory_discounted_cvar,'joint_trajectory_average_cvar':joint_trajectory_average_cvar,'joint_trajectory_cvar_profile':joint_trajectory_cvar_profile,'reactive_quantile':reactive_quantile,'reactive_discounted_tail':reactive_discounted_tail,'reactive_joint':reactive_joint,'reactive_joint_discounted':reactive_joint_discounted,'reactive_joint_reset':reactive_joint_reset,'reactive_history':reactive_history,'reactive_discounted':reactive_discounted,'reactive_block_average':reactive_block_average,'reactive_reset_discounted':reactive_reset_discounted,'reactive_password':reactive_password,'reactive_history_profile':reactive_history_profile,'reactive_markov':reactive_markov,'reactive_polytope':reactive_polytope,'joint_structural_average_bounds':joint_structural_average_bounds,'joint_structural_reset_discounted':joint_structural_reset_discounted,'joint_structural':joint_structural,'joint_structural_discounted':joint_structural_discounted,'joint_structural_reset_average':joint_structural_reset_average,'joint_structural_profile':joint_structural_profile,'causal_factor_audit':causal_factor_audit,'causal_factor_bounds':causal_factor_bounds,'causal_factor_profile':causal_factor_profile,'causal_factor_relaxation':causal_factor_relaxation,'causal_factor_game':causal_factor_game,'causal_factor_evaluate':causal_factor_evaluate,'causal_factor_separation':causal_factor_separation,'causal_factor_linear':causal_factor_linear,'temporal_structural_audit':temporal_structural_audit,'temporal_structural_profile':temporal_structural_profile,'temporal_structural_discounted_cvar':temporal_structural_discounted_cvar,'temporal_structural_crossing':temporal_structural_crossing,'temporal_structural_prefix':temporal_structural_prefix,'temporal_structural_discounted':temporal_structural_discounted,'temporal_structural_cvar':temporal_structural_cvar,'temporal_structural_source':temporal_structural_source,'temporal_structural_average':temporal_structural_average,'temporal_structural_endogenous':temporal_structural_endogenous,'structural_global_average':structural_global_average,'parametric_global_average':parametric_global_average,'structural_endogenous':structural_endogenous,'structural_global_discounted':structural_global_discounted,'structural_persistent_bounds':structural_persistent_bounds,'structural_audit':structural_audit,'structural_profile':structural_profile,'structural_bounds':structural_bounds,'structural_cvar':structural_cvar,'structural_fixed':structural_fixed,'structural_dynamic_bounds':structural_dynamic_bounds,'structural_game':structural_game,'unlimited_passive_pair':unlimited_passive_pair,'unlimited_oracle':unlimited_oracle,'unlimited_comparator_game':unlimited_comparator_game,'unlimited_comparator_profile':unlimited_comparator_profile,'unlimited_comparator_quantile':unlimited_comparator_quantile,'unlimited_passive_oracle':unlimited_passive_oracle,'unlimited_binary_memory':unlimited_binary_memory,'unlimited_oscillation':unlimited_oscillation,'infinite_endogenous_enumerated':infinite_endogenous_enumerated,'infinite_endogenous_pair':infinite_endogenous_pair,'infinite_endogenous_game':infinite_endogenous_game,'infinite_endogenous_quantile':infinite_endogenous_quantile,'infinite_endogenous_profile':infinite_endogenous_profile,'infinite_endogenous_lockin':infinite_endogenous_lockin,'random_comparator_limit':random_comparator_limit,'random_comparator_quantile':random_comparator_quantile,'random_comparator_discounted':random_comparator_discounted,'random_comparator_uniform':random_comparator_uniform,'random_comparator_synthesis':random_comparator_synthesis,'random_comparator_profile':random_comparator_profile,'random_comparator_cvar':random_comparator_cvar,'random_comparator_crossing':random_comparator_crossing,'nested_cvar_tree':nested_cvar_tree,'nested_cvar':nested_cvar,'nested_cvar_profile':nested_cvar_profile,'nested_cvar_nonstationary':nested_cvar_nonstationary,'nested_cvar_mdp':nested_cvar_mdp,'nested_cvar_infinite':nested_cvar_infinite,'nested_cvar_average':nested_cvar_average,'controller_cardinal_profile':controller_cardinal_profile,'synthesize_controller':synthesize_controller,'synthesize_switching':synthesize_switching,'synthesize_uniform':synthesize_uniform,'controller_memory_profile':controller_memory_profile,'nonstationary_anytime_regret':nonstationary_anytime_regret,'anytime_regret':anytime_regret,'anytime_quantile':anytime_quantile,'undiscounted_controller':undiscounted_controller,'undiscounted_bandit':undiscounted_bandit,'undiscounted_lockin':undiscounted_lockin,'undiscounted_persistent':undiscounted_persistent,'counterfactual_transport':counterfactual_transport,'counterfactual_process':counterfactual_process,'counterfactual_regret':counterfactual_regret,'counterfactual_quantile':counterfactual_quantile,'counterfactual_profile':counterfactual_profile,'counterfactual_cvar_transport':counterfactual_cvar_transport,'endogenous_cvar':endogenous_cvar,'endogenous_discounted_quantile':endogenous_discounted_quantile,'endogenous_discounted_tail':endogenous_discounted_tail,'endogenous_tail_regret':endogenous_tail_regret,'endogenous_quantile_regret':endogenous_quantile_regret,'endogenous_tail_profile':endogenous_tail_profile,'endogenous_tail_lockin':endogenous_tail_lockin,'minimax_cvar':minimax_cvar,'continuous_cvar':continuous_cvar,'discounted_cvar':discounted_cvar,'nonstationary_cvar':nonstationary_cvar,'tail_regret':tail_regret,'quantile_regret':quantile_regret,'discounted_quantile_regret':discounted_quantile_regret,'nonstationary_tail_regret':nonstationary_tail_regret,'regret_concentration':regret_concentration,'continuous_tail_regret':continuous_tail_regret,'temporal_pomdp_order_scan':temporal_pomdp_order_scan,'temporal_bernoulli_rate':temporal_bernoulli_rate,'fit_temporal_pomdp':fit_temporal_pomdp,'temporal_pomdp_switch_scan':temporal_pomdp_switch_scan,'temporal_pomdp_recovery':temporal_pomdp_recovery,'temporal_pomdp_equivalence':temporal_pomdp_equivalence,'endogenous_game':endogenous_game,'endogenous_profile':endogenous_profile,'endogenous_lockin':endogenous_lockin,'minimax_change_detection':minimax_change_detection,'exchangeable_change_detection':exchangeable_change_detection,'conditional_split_test':conditional_split_test,'permutation_change_scan':permutation_change_scan,'change_scan_power':change_scan_power,'continuous_drift_regret':continuous_drift_regret,'perfect_tracking':perfect_tracking,'nonstationary_regret':nonstationary_regret,'nonstationary_filter':nonstationary_filter,'nonstationary_replan':nonstationary_replan,'drift_windows':drift_windows,'nonstationary_blocks':nonstationary_blocks,'discounted_regret':discounted_regret,'minimax_regret':minimax_regret,'continuous_regret':continuous_regret,'symmetric_bandit_regret':symmetric_bandit_regret,'continuous_symmetric_bandit':continuous_symmetric_bandit,'bandit_regret_rate':bandit_rate,'pomdp_recovery':pomdp_recovery,'fit_pomdp':fit_pomdp,'pomdp_model_analysis':pomdp_model_analysis,'pomdp_order_scan':pomdp_order_scan,'continuous_exploration':continuous_exploration,'continuous_experiment_design':continuous_experiment_design,'fit_continuous_design':fit_continuous_design,'active_learn':active_learn,'exploration_design':exploration_design,'learn_hidden_parametric':learn_hidden_parametric,'aggregate_infinite_policies':aggregate_policies,'robust_average':robust_average,'asymptotic_profile':asymptotic_profile,'algebraic_robust':algebraic_robust,'polynomial_bound':polynomial_bound,'treewidth_witness_profile':treewidth_witness_profile,'treewidth_vector_profile':treewidth_vector_profile,'sparse_robust_profile':sparse_robust_profile,'treewidth_density_profile':treewidth_density_profile,'optimal_witness_coupling':optimal_witness_coupling,'multidimensional_robust':multidimensional_robust,'l2_robust':l2_robust,'smooth_robust':smooth_robust,'robust_cardinal_law':robust_cardinal_law,'divergence_robust':divergence_robust,'learn_kernel':learn_kernel,'learn_catalog':learn_catalog,'robust_infinite':robust_infinite,'nonrectangular_robust':nonrectangular_robust,'cover_density_profile':density_profile,'sparse_profile':sparse_profile,'conditional_robust':conditional_robust,'vector_adaptive_profile':vector_adaptive_profile,'cardinal_law':cardinal_law,'adaptive_profile':adaptive_profile,'expected_cost':expected_cost,'expected_discounted_cost':expected_discounted_cost,'infinite':infinite,'dynamic':dynamic,'adaptive':adaptive,'topology':topology,'global_capacity':global_capacity,'combinatorial':optimize,'vector':vector_audit,'hypergraph':hypergraph,'robust':robust,'repeated':repeated,'allocation':allocation,'audit':engine.audit,'temporal':engine.temporal,'capacity':engine.capacity,'sampling':engine.sampling,'catalog':engine.catalog,'screen':engine.screen};jobs={name:allowed[v['kind']](**{k:x for k,x in v.items() if k!='kind'}) for name,v in doc['jobs'].items()};publish(args.out,jobs,dict(source=args.source.name,source_sha256=sha(args.source)))
if __name__=='__main__':main()
