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
    return publish(out,jobs,dict(protocol='abstract-reference-6.13',scope='synthetic only',python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,generation_seconds=time.perf_counter()-t))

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
    doc=json_read(args.source);allowed={'robust_cardinal_law':robust_cardinal_law,'divergence_robust':divergence_robust,'learn_kernel':learn_kernel,'learn_catalog':learn_catalog,'robust_infinite':robust_infinite,'nonrectangular_robust':nonrectangular_robust,'cover_density_profile':density_profile,'sparse_profile':sparse_profile,'conditional_robust':conditional_robust,'vector_adaptive_profile':vector_adaptive_profile,'cardinal_law':cardinal_law,'adaptive_profile':adaptive_profile,'expected_cost':expected_cost,'expected_discounted_cost':expected_discounted_cost,'infinite':infinite,'dynamic':dynamic,'adaptive':adaptive,'topology':topology,'global_capacity':global_capacity,'combinatorial':optimize,'vector':vector_audit,'hypergraph':hypergraph,'robust':robust,'repeated':repeated,'allocation':allocation,'audit':engine.audit,'temporal':engine.temporal,'capacity':engine.capacity,'sampling':engine.sampling,'catalog':engine.catalog,'screen':engine.screen};jobs={name:allowed[v['kind']](**{k:x for k,x in v.items() if k!='kind'}) for name,v in doc['jobs'].items()};publish(args.out,jobs,dict(source=args.source.name,source_sha256=sha(args.source)))
if __name__=='__main__':main()
