"""Rational finite witness coupling and cardinal coefficient contracts."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from .protocol import need
from .profile_contract import key
from .verify_cardinal_law import plans,plan_data,ratio,separated_ratio
from .verify_robust_cardinal import (setup,witness_models,selected,explicit_enabled,
    masks,aggregate)
from .vector_contract import value

MAX_COLUMNS=12000
MAX_CELLS=3000000
MAX_PLANS=32


def family_setup(job):
    """Finite polyhedral or bounded continuous recovery contract."""
    kind=job['kind']
    if kind=='smooth_robust':
        from .smooth_contract import prepare_smooth,effective_dimension
        spec,base,ts,grid,_,errors=prepare_smooth(**job['model']);r=effective_dimension(spec);err=max(errors)
    elif kind=='l2_robust':
        from .l2_contract import prepare_l2
        spec,base,ts,grid,err=prepare_l2(**job['model']);r=len(spec['box'])
    else:
        spec,ts,a,n,q,r=setup(job);return spec,ts,a,n,q,r,None,None
    from .verify_cardinal_law import plan_count
    return spec,ts,grid,len(spec['initial']),0 if ts[0] is None else plan_count(ts[0]),r,base,err


def family_selected(job,R,n):
    from .profile_contract import subsets
    if job['kind'] not in ('smooth_robust','l2_robust'):return [(J,None) for J in selected(job,R,n)]
    out=[]
    for ell in range(1,n+1):
        cand=[]
        for J in subsets(n):
            k=key(J)
            if len(J)!=ell or k not in job['subproblems']:continue
            sub=job['subproblems'][k];passes=sub if job['kind']=='smooth_robust' else sub['passes']
            for i,p in enumerate(passes):
                if p['discrete']['master'] is None:continue
                z=R['subfamily_reports'][k]['passes'][i];inf=z['status']=='infeasible';D=Q(z['bounds'][0]) if not inf else Q(p['discrete']['master']['evaluation']['violation_lower'])
                cand.append(((inf,D,k,i),J,i))
        if cand:
            _,J,i=max(cand);out.append((J,i))
    return out


def eval_plan(plan,w):
    """Exact Bayes for polyhedral losses; certified lower envelope for continuous losses."""
    cost,leaves=plan;v=sum(a*b for a,b in zip(cost,w))
    for rows,mass,err,affines,box in leaves:
        d=min(sum(a*b for a,b in zip(row,w)) for row in rows)
        if err is not None:
            d=max(Q(0),d-err*sum(a*b for a,b in zip(mass,w)))
            for intercept,slopes in affines:
                c=sum(a*b for a,b in zip(intercept,w));g=[sum(a*b for a,b in zip(col,w)) for col in slopes]
                d=max(d,c+sum(min(x*l,x*h) for x,(l,h) in zip(g,box)))
        v+=d
    return v


def plan_tables(job,spec,ts,a,J,base=None,err=None,pass_index=None):
    """Per-plan restricted Bayes, exact for polyhedra and lower bounds otherwise."""
    exact=base is None;entry=job['subproblems'][key(J)];affine=[];box=None
    if exact:
        c=entry['master'];W=witness_models(job,spec,ts,entry)
        g,s,F=map(spec.get,('g','s','facets'));L=[[value(d,x,f)/v for x,f,v in zip(g,F,s)] for d in a]
    else:
        from .smooth_contract import models_for,enriched_menu,loss_grad
        from .l2_contract import menu_for,loss_bounds,sqrt_bounds,sq
        from .verify_expected import dot
        smooth=job['kind']=='smooth_robust';sub=(entry if smooth else entry['passes'])[pass_index];entry=sub['discrete'];c=entry['master'];b,menu=(enriched_menu if smooth else menu_for)(spec,base,ts,a,sub['extra_actions']);W=models_for(spec,b,ts,entry);L=b['loss_table'];box=spec['box'];g=spec['g'];n=len(g)
        # Any tangent or unit ball support is valid for every leaf. Reuse verified
        # continuous anchors, plus a bounded number of grid/enriched points.
        anchors=[tuple(z) for z in (sub.get('anchors') or []) if z is not None] if smooth else [tuple(z['action']) for z in (sub.get('dual') or []) if z is not None]
        anchors=list(dict.fromkeys(anchors+list(map(tuple,menu))))[:64]
        for aa in anchors:
            aa=list(map(Q,aa));row=[]
            for x in range(n):
                if smooth:
                    v,u=loss_grad(spec,x,aa);row.append((v-dot(u,aa),u))
                else:
                    z=[u-v for u,v in zip(aa,g[x])];upper=sqrt_bounds(sq(z),spec['digits'])[1];u=[v/(upper*spec['s'][x]) for v in z] if upper else [Q(0)]*len(aa);row.append((-dot(u,g[x]),u))
            affine.append(row)
        if not smooth:
            for z in (sub.get('dual') or []):
                if z is None:continue
                row=[]
                for x,u in enumerate(z['directions']):
                    u=[Q(v)/spec['s'][x] for v in u];row.append((-dot(u,g[x]),u))
                if row not in affine:affine.append(row)
                if len(affine)>=64:break
    l=len(J);p=list(map(Q,c['prior']));mu=list(map(Q,c['multipliers'])) if spec['expected_budget'] is not None else [Q(0)]*len(p)
    need(len(p)==len(mu)==len(W)*l,'prior dimensions')
    active=[i for i in range(l) if sum(p[i::l])+sum(mu[i::l])>0]
    need(bool(active),'empty dual support')
    lam=[sum(p[i::l]) for i in active];muu=[sum(mu[i::l]) for i in active]
    B=[Q(0)]*len(active) if spec['expected_budget'] is None else [spec['expected_budget'][J[i]] for i in active]
    off=[u*b for u,b in zip(muu,B)];I=[spec['initial'][J[i]] for i in active];h=len(active)
    tables=[];plan_rows=[]
    for plan in plans(ts[0]):
        P=[plan_data(t,plan,I) for t in W]
        cost=[sum((spec['gamma']*p[b*l+i]+mu[b*l+i])*P[b][1][ii] for b in range(len(W))) for ii,i in enumerate(active)];leaves=[]
        for z in range(len(P[0][0])):
            masses=[[sum(p[b*l+i]*P[b][0][z][ii][x] for b in range(len(W))) for x in range(len(g))] for ii,i in enumerate(active)]
            dl=[[sum(w*v for w,v in zip(mass,loss)) for mass in masses] for loss in L];af=[]
            for row in affine:
                intercept=[sum(w*b for w,(b,u) in zip(mass,row)) for mass in masses];slopes=[[sum(w*u[j] for w,(b,u) in zip(mass,row)) for mass in masses] for j in range(len(box))];af.append((intercept,slopes))
            leaves.append((dl,[sum(m) for m in masses],err,af,box))
        data=(cost,leaves);plan_rows.append(data)
        vals={m:eval_plan(data,[Q((m>>i)&1) for i in range(h)]) for m in masks(h)}
        tables.append(vals)
    cap={m:min(t[m] for t in tables) for m in masks(h)}
    full=(1<<h)-1;gross=cap[full];D=gross-sum(off)
    ev=c['evaluation'];need(sum(lam) in (0,1),'risk mass')
    if ev['status']=='infeasible':need(sum(lam)==0 and D==Q(ev['violation_lower']),'infeasibility dual mismatch')
    elif exact:need(sum(lam)==1 and max(Q(0),D)>=Q(ev['bounds'][0]),'risk dual mismatch')
    else:need(sum(lam)==1,'continuous risk mass')
    return dict(active=[J[i] for i in active],lam=lam,offset=off,tables=tables,cap=cap,gross=gross,unconstrained=not any(mu),table_exact=exact,plan_rows=plan_rows,pass_index=pass_index)

def lp_contract(tables,h,d,mode):
    """A z<=b, z>=0. Columns are tuples of local edges or relaxed union edges.
    Rows are (plan, subset) in canonical order. Each column contains a 1 at
    the rows whose subset contains the corresponding edge.
    """
    need(mode in ('coupling','union'),'packing mode')
    full=(1<<h)-1
    choices=[[m for m in masks(h) if m.bit_count()<=d and t[m]>0] for t in tables]
    if not all(choices):choices=[[] for t in tables]
    ncol=prod(map(len,choices));nrows=len(tables)*full
    if ncol>MAX_COLUMNS or ncol*nrows>MAX_CELLS:return None
    tuples=list(product(*choices));rows=[(e,m) for e in range(len(tables)) for m in masks(h)]
    b=[tables[e][m] for e,m in rows];columns=[];unions=[]
    for ts in tuples:
        u=0
        for t in ts:u|=t
        unions.append(u)
        columns.append([e*full+m-1 for e,t in enumerate(ts) for m in masks(h) if t&m==t])
    return dict(columns=columns,b=b,unions=unions,tuples=tuples,full_row=full-1,rows=rows)


def objective(L,k,h):return [ratio(min(k,h),h,u.bit_count()) for u in L['unions']]


def vector(raw,n):
    need(isinstance(raw,dict),'sparse vector');v={}
    for i,z in raw.items():
        j=int(i);need(str(j)==i and 0<=j<n,'sparse index');q=Q(z);need(q>0,'positive sparse coefficient');v[j]=q
    return v


def check_lp(L,c,cert):
    """Independent exact primal/dual validation (no numerical optimizer)."""
    need(set(cert)=={'primal','dual'},'LP certificate fields');cols=L['columns'];b=L['b']
    x=vector(cert['primal'],len(cols));y=vector(cert['dual'],len(b));load=[Q(0)]*len(b)
    for j,v in x.items():
        for i in cols[j]:load[i]+=v
    need(all(v<=w for v,w in zip(load,b)),'primal capacity exceeded')
    need(all(sum(y.get(i,Q(0)) for i in col)>=cj for col,cj in zip(cols,c)),'dual covering violated')
    lo=sum((c[j]*v for j,v in x.items()),Q(0));hi=sum((b[i]*v for i,v in y.items()),Q(0));need(lo<=hi,'LP gap')
    return lo,hi,sum(x.values(),Q(0))


def harmonic(tables,lam,h,r,k):
    """Optimal allocation of integer cardinal slots for a plan-specific harmonic law.
    Each plan contributes its own Bayes B_e, not min B_e. No cost constraints.
    """
    q=len(tables);full=(1<<h)-1;B=[t[full] for t in tables];d=min(r+1,h)
    if not min(B) or k<q*d:return Q(0),[]
    dp={0:(Q(0),[])}
    for be in B:
        nxt={}
        for u,(cost,ks) in dp.items():
            for j in range(d,min(h,k-u)+1):
                v=cost+1/(be*ratio(j,h,d));z=u+j
                if z not in nxt or v<nxt[z][0]:nxt[z]=(v,ks+[j])
        dp=nxt
    if not dp:return Q(0),[]
    cost,ks=min(dp.values(),key=lambda z:(z[0],z[1]));return 1/cost,ks


def tilt_matrix(tables,lam,off,S):
    """Columns: normalized restrictions of the same prior. Rows: plans.
    Negative net Bayes entries are allowed when budgets exist.
    """
    T=[m for m in range(1,S+1) if m&S==m and aggregate(lam,m)>0]
    return T,[[(t[m]-aggregate(off,m))/aggregate(lam,m) for m in T] for t in tables]


def check_tilt(tables,lam,off,S,cert):
    T,A=tilt_matrix(tables,lam,off,S);need(bool(T),'empty tilt support')
    p=vector(cert,len(T));need(sum(p.values())==1,'tilt prior mass')
    # Concavity of every plan's Bayes risk gives this bound, even with negative net entries.
    return min(sum(v*row[j] for j,v in p.items()) for row in A)


def fixed_contract(edges,h):
    """Multi-marginal transport with prescribed rational marginals."""
    E=[{int(t):Q(v) for t,v in e.items()} for e in edges];mass=sum(E[0].values(),Q(0));need(all(sum(e.values(),Q(0))==mass and all(0<t<1<<h and v>0 for t,v in e.items()) for e in E),'fixed marginals')
    choices=[sorted(e) for e in E];ncol=prod(map(len,choices));nrows=sum(map(len,choices))
    if ncol>MAX_COLUMNS or ncol*nrows>MAX_CELLS:return None
    rows=[(e,t) for e,ts in enumerate(choices) for t in ts];idx={z:i for i,z in enumerate(rows)}
    ts=list(product(*choices));cols=[[idx[e,t] for e,t in enumerate(z)] for z in ts];us=[]
    for z in ts:
        u=0
        for t in z:u|=t
        us.append(u)
    return dict(columns=cols,b=[E[e][t] for e,t in rows],tuples=ts,unions=us,rows=rows,first_rows=list(range(len(choices[0]))),mass=mass)


def check_fixed(L,c,cert):
    need(set(cert)=={'primal','potentials'},'fixed transport fields');cols=L['columns'];b=L['b'];x=vector(cert['primal'],len(cols));y=list(map(Q,cert['potentials']));need(len(y)==len(b),'dual potential size');load=[Q(0)]*len(b)
    for j,v in x.items():
        for i in cols[j]:load[i]+=v
    need(load==b,'fixed marginal equality')
    need(all(sum(y[i] for i in col)>=cj for col,cj in zip(cols,c)),'fixed dual covering violated')
    lo=sum((c[j]*v for j,v in x.items()),Q(0));hi=sum((bi*yi for bi,yi in zip(b,y)),Q(0));need(lo<=hi,'fixed transport gap')
    return lo,hi,L['mass']


def product_value(L,c):
    mass=L['mass']
    if not mass:return Q(0)
    return sum((cj*prod(L['b'][i] for i in col)/mass**(len(col)-1) for col,cj in zip(L['columns'],c)),Q(0))


def check_full(L,c,G,cert):
    """Joint transport with mandatory total mass G and a free dual multiplier."""
    need(set(cert)=={'primal','dual','mass_potential'},'full coupling fields');cols=L['columns'];b=L['b'];x=vector(cert['primal'],len(cols));y=vector(cert['dual'],len(b));z=Q(cert['mass_potential']);load=[Q(0)]*len(b)
    need(sum(x.values(),Q(0))==G,'full coupling mass')
    for j,v in x.items():
        for i in cols[j]:load[i]+=v
    need(all(v<=w for v,w in zip(load,b)),'full coupling capacity')
    need(all(sum(y.get(i,Q(0)) for i in col)+z>=cj for col,cj in zip(cols,c)),'full coupling dual')
    lo=sum((c[j]*v for j,v in x.items()),Q(0));hi=sum((b[i]*v for i,v in y.items()),Q(0))+G*z;need(lo<=hi,'full coupling gap');return lo,hi,G


def reduced_plans(tables):
    """Inclusion-minimal envelope-preserving list (not minimum cardinality)."""
    cap={m:min(t[m] for t in tables) for m in tables[0]};keep=list(range(len(tables)))
    for i in list(keep):
        rest=[j for j in keep if j!=i]
        if rest and all(min(tables[j][m] for j in rest)==b for m,b in cap.items()):keep=rest
    return keep


def reevaluate_tilt(data,S,cert):
    lam=data['lam'];off=data['offset'];T,A=tilt_matrix(data['tables'],lam,off,S);p=vector(cert,len(T));need(sum(p.values())==1,'tilt prior mass')
    w=[sum((v/aggregate(lam,T[j]) for j,v in p.items() if T[j]>>i&1),Q(0)) for i in range(len(lam))];need(sum(a*b for a,b in zip(lam,w))==1,'reweighted prior normalization')
    return min(eval_plan(e,w) for e in data['plan_rows'])-sum(a*b for a,b in zip(off,w))
