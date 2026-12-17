"""Exact partial CAD: conservative full projection, proof-producing lazy lifting.
No SMT solver. All pruned fibres are justified by constant truth or decisive
quantified children; free-coordinate cells are never omitted.
"""
from functools import cmp_to_key
from .cad_core import CAD, CADLimit, encode
from .cad_contract import raw_eliminate, layout, options, optimize_model
from .exact_real_contract import poly, conj, disj
from .protocol import need, canonical
KINDS={'partial_cad_eliminate','partial_cad_optimize','partial_cad_quantified_optimum','partial_cad_profile'}

def settings(strategy,pruning,ordering):
    need(strategy in ('ordered','sections_first','zero_first'),'partial CAD sample strategy')
    need(type(pruning) is bool,'pruning boolean')
    need(ordering in ('input','sparse_first'),'partial CAD variable ordering')
    return dict(strategy=strategy,pruning=pruning,ordering=ordering)

def reorder(raw,ordering):
    order,qs=layout(raw)
    if ordering=='input':return order,qs
    d=raw['dimension'];scores=[[] for _ in range(d)]
    def scan(f):
        if f['op']=='atom':
            p=poly(f['poly'],d)
            support={i for e in p for i,v in enumerate(e) if v}
            for i in support:scores[i].append((max(e[i] for e in p),len(support),len(p)))
        elif f['op']=='not':scan(f['arg'])
        else:
            for a in f.get('args',[]):scan(a)
    scan(raw['formula'])
    def key(i):return (sum(x[0]*x[1] for x in scores[i]),sum(x[2] for x in scores[i]),i)
    # Free order fixed; only commute variables within a same-kind block.
    start=len(raw['free_variables']);i=0
    while i<len(qs):
        j=i+1
        while j<len(qs) and qs[j]==qs[i]:j+=1
        order[start+i:start+j]=sorted(order[start+i:start+j],key=key);i=j
    return order,qs

def run(raw,strategy='zero_first',pruning=True,ordering='input',_factory=CAD,_controller=None):
    settings(strategy,pruning,ordering);order,qs=reorder(raw,ordering)
    d=raw['dimension'];free=len(raw['free_variables']);cad=_factory(d,order,options(raw['limits']))
    stats=dict(stacks=0,planned_children=0,visited_children=0,skipped_siblings=0,constant_fibres=0,terminal_evaluations=0,atom_evaluations=0)
    def combine(op,vs):
        if op=='and':return False if False in vs else True if all(v is True for v in vs) else None
        if op=='or':return True if True in vs else False if all(v is False for v in vs) else None
        a,b=vs
        return combine('or',[None if a is None else not a,b])
    def relation(v,r):return {'eq':v==0,'ne':v!=0,'gt':v>0,'ge':v>=0,'lt':v<0,'le':v<=0}[r]
    # Simplify only Boolean constants; no change to any nonconstant atom.
    def convert(f):
        op=f['op']
        if op=='atom':
            e=cad.expr(poly(f['poly'],d))
            if not e.free_symbols:return ('const',relation(cad.sign(e,()),f['relation']))
            return ('atom',e,f['relation'],1+max(i for i,x in enumerate(cad.x) if x in e.free_symbols))
        if op in ('true','false'):return ('const',op=='true')
        if op=='not':
            a=convert(f['arg']);return ('const',not a[1]) if a[0]=='const' else ('not',a)
        a=tuple(convert(x) for x in f['args']);v=combine(op,[x[1] if x[0]=='const' else None for x in a])
        if v is not None:return ('const',v)
        if op in ('and','or'):
            a=tuple(x for x in a if x[0]!='const')
            if len(a)==1:return a[0]
        return (op,a)
    def project_atoms(t):
        if t[0]=='atom':cad.add(t[1])
        elif t[0]=='not':project_atoms(t[1])
        elif t[0]!='const':
            for a in t[1]:project_atoms(a)
    def truth(t,base):
        op=t[0]
        if op=='const':return t[1]
        if op=='atom':
            if t[3]>len(base):return None
            stats['atom_evaluations']+=1;return relation(cad._sign(t[1],base[:t[3]]),t[2])
        if op=='not':
            v=truth(t[1],base);return None if v is None else not v
        if op=='implies':
            a=truth(t[1][0],base)
            if a is False:return True
            b=truth(t[1][1],base);return combine(op,[a,b])
        unknown=False
        for a in t[1]:
            v=truth(a,base)
            if (op=='and' and v is False) or (op=='or' and v is True):return v
            unknown|=v is None
        return None if unknown else op=='and'
    cad.free_cells=[];nodes=[]
    def walk(base,signs,parent):
        k=len(base)
        if k==d:
            stats['terminal_evaluations']+=1;v=truth(tree,base);need(v is not None,'partial CAD leaf undecided');return v
        if pruning and k>=free:
            v=truth(tree,base)
            if v is not None:
                stats['constant_fibres']+=1;nodes.append(dict(parent=parent,level=k,reason='constant',truth=v));return v
        roots=set();polys=levels[k]
        reduced=k==d-1 and hasattr(cad,'equational_roots')
        if reduced:
            roots=cad.equational_roots(base)
        else:
            for p in polys:
                r=cad._roots(p,base)
                if r is None:cad.nullifications+=1
                else:
                    roots.update(r);cad.degree_drops+=int(cad.specialized(p,base).degree()<cad.s.Poly(p,cad.x[k]).degree())
        roots=sorted(roots,key=cmp_to_key(cad.compare));indices=list(range(1,2*len(roots),2)) if reduced else list(range(2*len(roots)+1))
        def sample(i):
            if i%2:return roots[i//2]
            j=i//2;return cad.between(roots[j-1] if j else None,roots[j] if j<len(roots) else None)
        chosen_strategy=strategy
        if _controller is not None and k>=free and pruning:
            chosen_strategy=_controller.lifting(cad,k,roots,qs[k-free],parent,polys)
        if k>=free and pruning:
            if chosen_strategy=='sectors_first':indices.sort(key=lambda i:(i%2,i))
            elif chosen_strategy=='sections_first':indices.sort(key=lambda i:(not i%2,i))
            elif chosen_strategy=='zero_first':
                # Locate zero's section/sector without generating all sector samples.
                zero=next((2*j+1 for j,r in enumerate(roots) if r==0),None)
                if zero is None:zero=2*sum(cad.compare(r,cad.s.S.Zero)<0 for r in roots)
                indices.sort(key=lambda i:(i!=zero,not i%2,i))
        stats['stacks']+=1;stats['planned_children']+=len(indices)
        node=dict(parent=parent,level=k,reason='stack',roots=[encode(r) for r in roots],visited=[],truth=None);nodes.append(node)
        if reduced:node.update(reason='equational_sections',outside_truth=qs[k-free]=='forall',omitted_sectors=len(roots)+1)
        seen=set();values=[]
        for i in indices:
            cad.tick()
            if len(cad.cells)>=cad.limits['max_cells']:raise CADLimit('cell cap')
            c=sample(i);coords=base+(c,);sg=tuple(cad._sign(p,coords) for p in polys)
            if not reduced:need(sg not in seen,'partial CAD signatures not distinct')
            seen.add(sg)
            idx=len(cad.cells);cell=dict(parent=parent,level=k+1,index=i,section=bool(i%2),sample=encode(c),signs=list(sg),truth=None);cad.cells.append(cell);cad.stack_count[k]+=1;stats['visited_children']+=1;node['visited'].append(i)
            ans=walk(coords,signs+sg,idx);cell['truth']=ans;values.append(ans)
            if k+1==free:cad.free_cells.append((signs+sg,ans,coords))
            if pruning and k>=free and ans==(qs[k-free]=='exists'):
                if _controller is not None:_controller.decisive(k,i,ans)
                stats['skipped_siblings']+=len(indices)-len(values);node['truth']=ans;return ans
        if k>=free:node['truth']=any(values) if qs[k-free]=='exists' else all(values);return node['truth']
        return None
    try:
        tree=convert(raw['formula']);project_atoms(tree);levels=cad.project();ans=walk((),(),-1)
        projection=[[cad.sparse(p,k+1) for p in row] for k,row in enumerate(levels)]
        if not free:qf={'op':'true' if ans else 'false'}
        else:
            ps=[cad.sparse(p,free) for row in levels[:free] for p in row];fc=cad.free_cells
            need(len({s for s,_,_ in fc})==len(fc),'free CAD signatures not unique')
            selected=[s for s,t,_ in fc if t]
            qf={'op':'false'} if not selected else {'op':'true'} if len(selected)==len(fc) else disj(*(conj(*({'op':'atom','poly':p,'relation':{-1:'lt',0:'eq',1:'gt'}[v]} for p,v in zip(ps,sg))) for sg in selected))
        cert=dict(order=order,projection=projection,cells=cad.cells,proof=nodes)
        summary=dict(status='eliminated',truth=ans if not free else None,formula=qf,free_variables=raw['free_variables'],projection_polynomials=sum(map(len,levels)),cells_per_level=cad.stack_count,nullifications=cad.nullifications,degree_drops=cad.degree_drops,true_free_cells=sum(t for _,t,_ in cad.free_cells),statistics=stats,work=cad.work,certificates=1,exact=1)
        return summary,cert,cad
    except CADLimit as exc:
        return dict(status='unknown',reason=str(exc),truth=None,formula=None,free_variables=raw['free_variables'],statistics=stats,work=cad.work,certificates=1,exact=0),None,None

def endpoint(raw,sense,_runner=run,**opts):
    need(sense in ('min','max') and len(raw['free_variables'])==1,'endpoint contract')
    r,c,C=_runner(raw,**opts);out=dict(status='unknown',sense=sense,value=None,attainment='undetermined',certificates=1,exact=0,elimination=r)
    if C is None:return out|{'reason':r['reason']},c
    fc=C.free_cells;ids=[i for i,(_,v,_) in enumerate(fc) if v]
    if not ids:return out|dict(status='infeasible',exact=1),c
    i=ids[0] if sense=='min' else ids[-1]
    if i%2:return out|dict(status='optimal',value=encode(fc[i][2][0]),attainment='attained',exact=1),c
    j=i-1 if sense=='min' else i+1
    if not 0<=j<len(fc):return out|dict(status='unbounded',exact=1),c
    return out|dict(status='optimal',value=encode(fc[j][2][0]),attainment='not_attained',exact=1),c

def compute(k,m):
    opts=m['options'];settings(**opts)
    if k=='partial_cad_eliminate':r,c,_=run(m['elimination'],**opts);return r,c
    if k=='partial_cad_optimize':return endpoint(optimize_model(**m['optimization']),m['optimization']['sense'],**opts)
    if k=='partial_cad_quantified_optimum':return endpoint(m['elimination'],m['sense'],**opts)
    need(k=='partial_cad_profile','partial CAD kind')
    from itertools import combinations
    cs=m['constraints'];need(1<=len(cs)<=7,'profile size');checks=[];levels=[]
    for n in range(1,len(cs)+1):
        rows=[]
        for j in combinations(range(len(cs)),n):
            raw=raw_eliminate(m['dimension'],conj(m['domain'],*(cs[i] for i in j)),limits=m['limits']);r,c,_=run(raw,**opts);checks.append(dict(subset=list(j),summary=r,certificate=c));rows.append(r['truth'])
        levels.append('incompatible' if False in rows else 'compatible' if all(v is True for v in rows) else 'unknown')
    return dict(levels=levels,critical_order=next((i+1 for i,v in enumerate(levels) if v=='incompatible' and all(w=='compatible' for w in levels[:i])),None),certificates=len(checks),exact=sum(j['summary']['exact'] for j in checks)),checks

def verify(job):
    r,c=compute(job['kind'],job['model']);need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'partial CAD replay mismatch');return r
