"""Independent exact checker: no solver, NumPy, SciPy, or engine import."""
from fractions import Fraction as Q
from pathlib import Path
from .common import *
from .protocol import canonical,json_read,sha
import json

def same(a,b):return canonical(a)==canonical(b)
def rational(x):
    need(isinstance(x,(str,int,Q)) and not isinstance(x,bool),'rational field');need(not isinstance(x,str) or (len(x)<=20000 and 'e' not in x.lower()),'rational size');return Q(x)
def cert(r,K,g,s,offset=None):
    n,m=len(g),len(K[0]);a=list(map(rational,r['a']));p=list(map(rational,r['p']));need(len(a)==m and len(p)==n and min(p)>=0 and sum(p)==1,'certificate dimensions/prior')
    if 'K' in r:need(model(r['K'],r['g'],r['s'])==(K,g,s),'certificate model mismatch')
    D=Q(0)
    for v in range(m):
        w=[(p[i]*K[i][v]/s[i],g[i]) for i in range(n) if p[i] and K[i][v]]
        if w:D+=min(sum(q*abs(x-y) for q,y in w) for x in {y for q,y in w})
    R=loss(K,g,s,a);off=[Q(0)]*n if offset is None else offset;D-=sum(x*y for x,y in zip(p,off));U=max(x-y for x,y in zip(R,off))
    need(D==rational(r['D']) and U==rational(r['U']) and D<=U,'invalid primal-dual certificate')
    return D,U

def verify_audit(o):
    K,g,s=model(o['K'],o['g'],o['s']);n=len(g);js=subset_keys(n,o['mode']);need(set(o['certs'])=={key(j) for j in js},'subset coverage');B={}
    for j in js:B[key(j)]=cert(o['certs'][key(j)],[K[i] for i in j],[g[i] for i in j],[s[i] for i in j])
    v=summary(n,o['mode'],B,o['threshold'],o['epsilon'],o['tol']);need(same(v,o['summary']),'audit summary');return dict(summary=v,certificates=len(B),exact=sum(d==u for d,u in B.values()))

def verify_temporal(o):
    P=[model(K,o['g'],o['s'])[0] for K in o['phases']];K,g,s=model(P[0],o['g'],o['s']);need(all(len(k[0])==len(K[0]) for k in P) and len(o['local'])==len(P),'phase alignment');B=[cert(r,k,g,s) for r,k in zip(o['local'],P)];F=[r for k in P for r in k];G=g*len(P);S=s*len(P);low=cert(o['low'],F,G,S,[u for d,u in B for _ in g]);up=cert(o['up'],F,G,S,[d for d,u in B for _ in g]);I=[max(Q(0),low[0]),up[1]];need(I[0]<=I[1] and same(I,o['obstruction']),'obstruction bounds');return dict(local=B,obstruction=I,certificates=len(B)+2,exact=sum(d==u for d,u in B+[low,up]))

def verify_capacity(o):
    A,Z=Q(o['alpha']),Q(o['beta']);need(min(A,Z)>=0 and bool(o['original']) and bool(o['items']),'capacity parameters');base=o['original'];orig=[verify_temporal(x) for x in base];P=base[0]['phases'];need(all(same(x['phases'],P) and all(Q(z)==1 for z in x['s']) for x in base),'original alignment');P=[model(K,base[0]['g'])[0] for K in P];rows=[];count=sum(r['certificates'] for r in orig);exact=sum(r['exact'] for r in orig);names=set()
    for item in o['items']:
        need(item['name'] not in names,'duplicate encoder');names.add(item['name']);E=item['E'];coded=[encode(K,E) for K in P];need(len(item['reports'])==len(base),'functions');rs=[]
        for old,new in zip(base,item['reports']):
            need(same(new['phases'],coded) and same(new['g'],old['g']) and same(new['s'],old['s']),'coded alignment');rs.append(verify_temporal(new))
        count+=sum(r['certificates'] for r in rs);exact+=sum(r['exact'] for r in rs);B=[max(r['obstruction'][j] for r in rs) for j in (0,1)];flat=[(x,y) for r,b in zip(rs,orig) for x,y in zip(r['local'],b['local'])];D=[max([Q(0)]+[x[0]-y[1] for x,y in flat]),max(x[1]-y[0] for x,y in flat)];L=[max(x[j] for x,y in flat) for j in (0,1)];need(D[1]>=D[0],'garbling contradiction')
        for x,y in flat:need(x[1]>=y[0],'garbling contradiction')
        for r,b in zip(rs,orig):need(r['obstruction'][1]+D[1]>=b['obstruction'][0],'conservation contradiction')
        status='admissible' if D[1]<=A and L[1]<=Z else 'excluded' if D[0]>A or L[0]>Z else 'inconclusive';rows.append(dict(name=item['name'],states=len(E[0]),local_risk=L,degradation=D,obstruction=B,status=status))
    budgets=[];global_lower=max(Q(0),max(r['obstruction'][0] for r in orig)-A)
    for b in range(max((r['states']-1).bit_length() for r in rows)+1):
        possible=[r for r in rows if r['states']<=2**b and r['status']!='excluded'];feasible=[r for r in possible if r['status']=='admissible'];budgets.append(dict(bits=b,catalog_lower=min((r['obstruction'][0] for r in possible),default=None),catalog_upper=min((r['obstruction'][1] for r in feasible),default=None),global_lower=global_lower,feasible=len(feasible),possible=len(possible)))
    return dict(rows=rows,budgets=budgets,certificates=count,exact=exact)

def verify_sampling(o):
    C=o['counts'];need(bool(C) and bool(C[0]) and all(len(r)==len(C[0]) and all(type(x)is int and x>=0 for x in r) and sum(r)>0 for r in C),'counts');a=o['audit'];K,g,s=model(a['K'],a['g'],a['s']);need(K==[[Q(x,sum(r)) for x in r] for r in C],'counts alignment');R=[tv_radius(sum(r),len(r),len(C),o['alpha']) for r in C];need(same(R,o['radii']),'radii');eta=max((max(g)-min(g))*x/z for x,z in zip(R,s));need(eta==Q(a['epsilon']),'risk radius');return verify_audit(a)|{'radii':R,'confidence':1-Q(o['alpha']),'assumption':'fixed targets and scales, known fixed alphabet, iid categorical draws within each row'}

def verify_catalog(o):
    dev,test=o['development'],o['test'];need(bool(dev) and set(dev)==set(test),'candidate coverage');names=sorted(dev);rows=[];count=exact=0
    for name in names:
        a,b=dev[name],test[name];x,y=verify_audit(a),verify_audit(b);count+=x['certificates']+y['certificates'];exact+=x['exact']+y['exact'];K,g,s=model(a['K'],a['g'],a['s']);H,h,z=model(b['K'],b['g'],b['s']);need(len(K[0])==len(H[0]),'alphabet alignment');need(same(a['g'],dev[names[0]]['g']) and same(a['s'],dev[names[0]]['s']) and same(b['g'],test[names[0]]['g']) and same(b['s'],test[names[0]]['s']),'catalog targets');r=a['certs'][key(range(len(g)))];act=list(map(Q,r['a']));rows.append(dict(name=name,development=x['summary']['risk'],test_retrospective=y['summary']['risk'],test_frozen=max(loss(H,h,z,act))))
    chosen=min(rows,key=lambda r:(r['development'][1],r['name']));return dict(selected=chosen['name'],selected_test_frozen=chosen['test_frozen'],development_catalog_bounds=[min(r['development'][0] for r in rows),chosen['development'][1]],rows=rows,certificates=count,exact=exact)

def verify_screen(o):
    g=list(map(Q,o['g']));s=list(map(Q,o['s']));bank=[];inc=None;names=set();count=exact=cuts=0;refs=[]
    for step in o['steps']:
        need(step['name'] not in names,'duplicate candidate');names.add(step['name']);K,g,s=model(step['K'],g,s)
        vals=[]
        for p in bank:
            vals.append(sum(min(sum(p[i]*K[i][v]*abs(x-g[i])/s[i] for i in range(len(g))) for x in set(g)) for v in range(len(K[0]))))
        L=max(vals,default=None);need(same(L,step['lower']) and same(inc,step['before']),'triage bounds');cut=inc is not None and L is not None and L>=inc;need(cut==step['cut'],'triage decision')
        D,U=cert(step['reference'],K,g,s);refs.append((D,U));count+=1;exact+=D==U
        if cut:
            cuts+=1;need(U>=inc and 'online' not in step,'false discard')
        else:
            r=step['online'];D,U=cert(r,K,g,s);bank.append(list(map(Q,r['p'])));inc=U if inc is None else min(inc,U);count+=1;exact+=D==U
    need(bool(refs),'empty catalog');lo=min(d for d,u in refs);hi=min(u for d,u in refs);return dict(candidates=len(refs),discarded=cuts,online_solves=len(refs)-cuts,exhaustive_bounds=[lo,hi],selected_upper=inc,optimal_certified=lo==inc,certificates=count,exact=exact)

def verify_job(o):
    if o["kind"] == "empirical_count_compression":
        from .empirical_counts import verify_count_job
        return verify_count_job(o)
    if o["kind"] == "empirical_decision":
        from .empirical_verify import verify_empirical
        return verify_empirical(o)
    if o["kind"] in ("cad_schedule_minimax", "cad_schedule_learning"):
        from .cad_hierarchical import verify_schedule, verify_learning
        return (verify_schedule if o["kind"]=="cad_schedule_minimax" else verify_learning)(o)
    if o["kind"] == "cad_adaptive_migration":
        from .cad_adaptive_migration import verify_adaptive_job
        return verify_adaptive_job(o)
    if o["kind"] == "cad_global_budget":
        from .cad_global_budget import verify_budget_job
        return verify_budget_job(o)
    if o["kind"] == "cad_interengine_transfer":
        from .cad_transfer import verify_transfer_job
        return verify_transfer_job(o)
    if o["kind"] == "cad_explicit_transfer":
        from .cad_transfer import verify_explicit_transfer
        return verify_explicit_transfer(o)
    if o["kind"] == "cad_state_eliminate":
        from .cad_state import verify_state_job
        return verify_state_job(o)
    if o["kind"] == "cad_checkpoint_eliminate":
        from .cad_checkpoint import verify_checkpoint_job
        return verify_checkpoint_job(o)
    if o["kind"] == "internal_cad_routes":
        from .internal_cad_routes import verify_internal_cad_routes
        return verify_internal_cad_routes(o)
    if o["kind"] == "internal_cad_minimax":
        from .internal_cad_minimax import verify_internal_cad_minimax
        return verify_internal_cad_minimax(o)
    if o["kind"] == "internal_cad_learning":
        from .internal_cad_learning import verify_learned_internal_cad
        return verify_learned_internal_cad(o)
    if o["kind"] == "internal_cad_acquisition":
        from .internal_cad_acquisition import verify_internal_cad
        return verify_internal_cad(o)
    if o["kind"] == "selection_acquisition_cad_probe":
        from .acquisition_cad import verify_acquisition_cad_probe
        return verify_acquisition_cad_probe(o)
    if o["kind"] == "selection_acquisition_cad":
        from .acquisition_cad import verify_acquisition_cad
        return verify_acquisition_cad(o)
    if o["kind"].startswith("selection_obstruction_"):
        from .selection_obstruction import verify_selection_job
        return verify_selection_job(o)
    if o["kind"].startswith('contextual_cad_'):
        from .contextual_cad_contract import KINDS as contextual_cad_kinds
        need(o["kind"] in contextual_cad_kinds,'contextual CAD kind')
        from .contextual_cad_contract import verify
        return verify(o)
    from .learned_cad_contract import KINDS as learned_cad_kinds
    if o["kind"] in learned_cad_kinds:
        from .learned_cad_contract import verify
        return verify(o)
    from .adaptive_cad_contract import KINDS as adaptive_cad_kinds
    if o["kind"] in adaptive_cad_kinds:
        from .adaptive_cad_contract import verify
        return verify(o)
    from .local_cad_contract import KINDS as local_cad_kinds
    if o["kind"] in local_cad_kinds:
        from .local_cad_contract import verify
        return verify(o)
    from .equational_cad_contract import KINDS as equational_cad_kinds
    if o["kind"] in equational_cad_kinds:
        from .equational_cad_contract import verify
        return verify(o)
    from .partial_cad_contract import KINDS as partial_cad_kinds
    if o["kind"] in partial_cad_kinds:
        from .partial_cad_contract import verify
        return verify(o)
    from .rational_kernel_contract import KINDS as rational_kernel_kinds
    if o["kind"] in rational_kernel_kinds:
        from .rational_kernel_contract import verify
        return verify(o)
    from .policy_parameter_contract import KINDS as policy_parameter_kinds
    if o["kind"] in policy_parameter_kinds:
        from .policy_parameter_contract import verify
        return verify(o)
    from .polynomial_average_contract import KINDS as polynomial_average_kinds
    if o['kind'] in polynomial_average_kinds:
        from .polynomial_average_contract import verify
        return verify(o)
    from .infeasibility_contract import KINDS as infeasibility_kinds
    if o['kind'] in infeasibility_kinds:
        from .infeasibility_contract import verify
        return verify(o)
    from .cad_contract import KINDS as cad_kinds
    if o['kind'] in cad_kinds:
        from .cad_contract import verify
        return verify(o)
    from .automatic_algebraic_contract import KINDS as automatic_algebraic_kinds
    if o["kind"] in automatic_algebraic_kinds:
        from .automatic_algebraic_contract import verify
        return verify(o)
    from .exact_real_contract import KINDS as exact_real_kinds
    if o["kind"] in exact_real_kinds:
        from .exact_real_contract import verify
        return verify(o)
    from .dynamic_causal_contract import KINDS as dynamic_causal_kinds
    if o["kind"] in dynamic_causal_kinds:
        from .dynamic_causal_contract import verify
        return verify(o)
    from .joint_cvar_contract import KINDS as joint_cvar_kinds
    if o["kind"] in joint_cvar_kinds:
        from .joint_cvar_contract import verify
        return verify(o)
    from .reactive_history_contract import KINDS as reactive_kinds
    if o["kind"] in reactive_kinds:
        from .reactive_history_contract import verify
        return verify(o)
    from .joint_structural_contract import KINDS as joint_kinds
    if o["kind"] in joint_kinds:
        from .joint_structural_contract import verify
        return verify(o)
    from .causal_factor_contract import KINDS as causal_factor_kinds
    if o["kind"] in causal_factor_kinds:
        from .causal_factor_contract import verify
        return verify(o)
    from .temporal_structural_contract import KINDS as temporal_kinds
    if o["kind"] in temporal_kinds:
        from .temporal_structural_contract import verify
        return verify(o)
    from .global_average_contract import KINDS as global_average_kinds
    if o["kind"] in global_average_kinds:
        from .global_average_contract import verify
        return verify(o)
    from .structural_multiworld_contract import KINDS as structural_kinds
    if o["kind"] in structural_kinds:
        from .structural_multiworld_contract import verify
        return verify(o)
    from .unlimited_comparator_contract import KINDS as unlimited_kinds
    if o["kind"] in unlimited_kinds:
        from .unlimited_comparator_contract import verify
        return verify(o)
    from .infinite_endogenous_contract import KINDS as infinite_endogenous_kinds
    if o["kind"] in infinite_endogenous_kinds:
        from .infinite_endogenous_contract import verify
        return verify(o)
    from .random_comparator_contract import KINDS as random_comparator_kinds
    if o["kind"] in random_comparator_kinds:
        from .random_comparator_contract import verify
        return verify(o)
    from .nested_cvar_contract import KINDS as nested_kinds
    if o["kind"] in nested_kinds:
        from .nested_cvar_contract import verify
        return verify(o)
    from .controller_synthesis_contract import KINDS as synthesis_kinds
    if o["kind"] in synthesis_kinds:
        from .controller_synthesis_contract import verify
        return verify(o)
    from .undiscounted_contract import KINDS as undiscounted_kinds
    if o["kind"] in undiscounted_kinds:
        from .undiscounted_contract import verify
        return verify(o)
    from .counterfactual_contract import KINDS as coupling_kinds
    if o["kind"] in coupling_kinds:
        from .counterfactual_contract import verify
        return verify(o)
    if o['kind']=='endogenous_cvar':
        from .endogenous_cvar_contract import verify_causal_cvar
        return verify_causal_cvar(o)
    if o['kind'] in ('endogenous_tail_regret','endogenous_quantile_regret','endogenous_tail_profile','endogenous_tail_lockin','endogenous_discounted_quantile','endogenous_discounted_tail'):
        from .endogenous_tail_contract import verify
        return verify(o)
    if o['kind'] in ('minimax_cvar','continuous_cvar','discounted_cvar','nonstationary_cvar'):
        from .cvar_contract import verify
        return verify(o)
    if o['kind'] in ('tail_regret','quantile_regret','discounted_quantile_regret','nonstationary_tail_regret','regret_concentration','continuous_tail_regret'):
        from .tail_regret_contract import verify
        return verify(o)
    if o['kind'] in ('fit_temporal_pomdp','temporal_pomdp_switch_scan','temporal_pomdp_recovery','temporal_pomdp_equivalence','temporal_pomdp_order_scan','temporal_bernoulli_rate'):
        from .temporal_pomdp_contract import verify
        return verify(o)
    if o['kind'] in ('endogenous_game','endogenous_profile','endogenous_lockin'):
        from .endogenous_contract import verify_endogenous
        return verify_endogenous(o)
    if o['kind'] in ('minimax_change_detection','exchangeable_change_detection'):
        from .change_detection_contract import verify_change_detection,verify_exchangeable_detection
        return {'minimax_change_detection':verify_change_detection,'exchangeable_change_detection':verify_exchangeable_detection}[o['kind']](o)
    if o['kind'] in ('conditional_split_test','permutation_change_scan','change_scan_power'):
        from .change_nonparametric import verify_nonparametric_change
        return verify_nonparametric_change(o)
    if o['kind']=='continuous_drift_regret':
        from .nonstationary_continuous import verify_continuous_drift
        return verify_continuous_drift(o)
    if o['kind'] in ('nonstationary_regret','nonstationary_filter','nonstationary_replan','drift_windows','nonstationary_blocks','perfect_tracking'):
        from .nonstationary_contract import verify_nonstationary
        return verify_nonstationary(o)
    if o['kind']=='discounted_regret':
        from .regret_contract import verify_discounted_regret
        return verify_discounted_regret(o)
    if o['kind']=='minimax_regret':
        from .regret_contract import verify_regret
        return verify_regret(o)
    if o['kind']=='continuous_regret':
        from .regret_continuous import verify_continuous_regret
        return verify_continuous_regret(o)
    if o['kind'] in ('symmetric_bandit_regret','continuous_symmetric_bandit','bandit_regret_rate'):
        from .regret_bandit import verify_symmetric_regret,verify_continuous_bandit,verify_bandit_rate
        return {'symmetric_bandit_regret':verify_symmetric_regret,'continuous_symmetric_bandit':verify_continuous_bandit,'bandit_regret_rate':verify_bandit_rate}[o['kind']](o)

    from .verify_experiments import verify_robust,verify_repeated,verify_allocation
    from .verify_vector import verify_vector,verify_hypergraph
    from .verify_combinatorial import verify_combinatorial
    from .verify_global import verify_global
    from .verify_topology import verify_topology
    from .verify_conditional import verify_conditional
    from .verify_sparse_profile import verify_sparse_profile
    from .verify_cover_profile import verify_cover_profile
    from .verify_vector_adaptive import verify_vector_adaptive
    from .verify_profile import verify_profile
    from .verify_cardinal_law import verify_cardinal_law
    from .verify_expected import verify_expected
    from .verify_infinite import verify_infinite
    from .verify_dynamic import verify_dynamic
    from .verify_adaptive import verify_adaptive
    from .verify_nonrectangular import verify_nonrectangular
    from .verify_robust_infinite import verify_robust_infinite
    from .verify_learning import verify_learning
    from .verify_divergence import verify_divergence
    from .verify_robust_cardinal import verify_robust_cardinal
    from .verify_smooth import verify_smooth
    from .verify_l2 import verify_l2
    from .verify_multidimensional import verify_multidimensional
    from .verify_coupling import verify_coupling
    from .sparse_robust import verify_sparse_robust
    from .treewidth_profile import verify_treewidth_profile
    from .treewidth_transfer import verify_treewidth_witness,verify_treewidth_vector
    from .algebraic import verify_polynomial_bound
    from .verify_asymptotic import verify_average,verify_asymptotic_profile
    from .infinite_cardinal import verify_aggregation
    from .verify_active_learning import verify_active_learning
    from .hidden_parametric import verify_hidden_parametric
    from .continuous_exploration_contract import verify_continuous_exploration
    from .continuous_design import verify_continuous_design,verify_continuous_fit
    from .pomdp_contract import verify_pomdp_fit,verify_pomdp_models,verify_pomdp_orders,verify_pomdp_recovery
    return {'pomdp_recovery':verify_pomdp_recovery,'fit_pomdp':verify_pomdp_fit,'pomdp_model_analysis':verify_pomdp_models,'pomdp_order_scan':verify_pomdp_orders,'continuous_exploration':verify_continuous_exploration,'continuous_experiment_design':verify_continuous_design,'fit_continuous_design':verify_continuous_fit,'active_learn':verify_active_learning,'exploration_design':verify_active_learning,'learn_hidden_parametric':verify_hidden_parametric,'aggregate_infinite_policies':verify_aggregation,'robust_average':verify_average,'asymptotic_profile':verify_asymptotic_profile,'polynomial_bound':verify_polynomial_bound,'treewidth_witness_profile':verify_treewidth_witness,'treewidth_vector_profile':verify_treewidth_vector,'sparse_robust_profile':verify_sparse_robust,'treewidth_density_profile':verify_treewidth_profile,'optimal_witness_coupling':verify_coupling,'multidimensional_robust':verify_multidimensional,'l2_robust':verify_l2,'smooth_robust':verify_smooth,'robust_cardinal_law':verify_robust_cardinal,'divergence_robust':verify_divergence,'learn_kernel':verify_learning,'learn_catalog':verify_learning,'robust_infinite':verify_robust_infinite,'nonrectangular_robust':verify_nonrectangular,'cover_density_profile':verify_cover_profile,'sparse_profile':verify_sparse_profile,'conditional_robust':verify_conditional,'vector_adaptive_profile':verify_vector_adaptive,'cardinal_law':verify_cardinal_law,'adaptive_profile':verify_profile,'expected_cost':verify_expected,'expected_discounted_cost':verify_expected,'infinite':verify_infinite,'dynamic':verify_dynamic,'adaptive':verify_adaptive,'topology':verify_topology,'global_capacity':verify_global,'combinatorial':verify_combinatorial,'vector':verify_vector,'hypergraph':verify_hypergraph,'robust':verify_robust,'repeated':verify_repeated,'allocation':verify_allocation,'audit':verify_audit,'temporal':verify_temporal,'capacity':verify_capacity,'sampling':verify_sampling,'catalog':verify_catalog,'screen':verify_screen}[o['kind']](o)

def verify_file(path,expected_sha=None):
    path=Path(path);need(expected_sha is None or sha(path)==expected_sha,'digest mismatch');o=json_read(path);need(o['schema']=='mobs-1.0' and bool(o['jobs']),'bundle schema');r={name:verify_job(job) for name,job in o['jobs'].items()};need(same(r,o['report']),'report mismatch');return dict(jobs=len(r),certificates=sum(x['certificates'] for x in r.values()),exact=sum(x['exact'] for x in r.values()),report=r)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('bundle',type=Path);p.add_argument('--sha256');a=p.parse_args();print(canonical(verify_file(a.bundle,a.sha256)))
