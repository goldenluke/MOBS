"""Complete-matrix regret and one-step off-policy evaluation.
IPS/DR require known logging and target distributions, not only selected propensity.
"""
from fractions import Fraction as Q
from .protocol import need

def _dist(d):
    need(isinstance(d,dict) and bool(d),'distribution');p={k:Q(v) for k,v in d.items()};need(min(p.values())>=0 and sum(p.values())==1,'distribution mass');return p

def evaluate(records):
    need(bool(records),'empty evaluation');ips=Q(0);dr=Q(0);weights=[];has_dr=all('predictions' in r for r in records)
    for r in records:
        p=_dist(r['logging']);q=_dist(r['target']);a=r['action'];y=Q(r['reward']);need(0<=y<=1,'normalized reward');need(set(p)==set(q) and a in p and p[a]>0,'logging action');need(all(p[k]>0 or q[k]==0 for k in q),'target outside logging support')
        if 'selection_probability' in r:need(Q(r['selection_probability'])==p[a],'propensity mismatch')
        w=q[a]/p[a];weights.append(w);ips+=w*y
        if has_dr:
            m={k:Q(v) for k,v in r['predictions'].items()};need(set(m)==set(p) and all(0<=v<=1 for v in m.values()),'reward model');dr+=sum(q[k]*m[k] for k in q)+w*(y-m[a])
    n=len(records);ss=sum(w*w for w in weights);return dict(n=n,ips=ips/n,doubly_robust=dr/n if has_dr else None,effective_sample_size=sum(weights)**2/ss if ss else Q(0),max_weight=max(weights),scope='one-step; requires valid logging propensities and out-of-sample nuisance predictions')

def regret(matrix,actions):
    need(bool(matrix) and len(matrix)==len(actions),'matrix/action alignment');routes=set(matrix[0]);need(bool(routes) and all(set(row)==routes for row in matrix),'complete action matrix')
    ls=[{k:Q(v) for k,v in row.items()} for row in matrix];need(all(a in row and min(row.values())>=0 for row,a in zip(ls,actions)),'loss/action')
    actual=sum(row[a] for row,a in zip(ls,actions));oracle=sum(min(row.values()) for row in ls);fixed=min(sum(row[k] for row in ls) for k in routes)
    return dict(total_loss=actual,oracle_loss=oracle,best_fixed_loss=fixed,regret_oracle=actual-oracle,regret_fixed=actual-fixed)

def indistinguishable_two_route_control():
    """Exact minimax certificate for losses ((0,1),(1,0)).
    Uniform dual mixture bounds all policies below by 1/2; uniform policy attains it.
    Full identity admits zero loss. No statistical inference is involved.
    """
    p=Q(1,2);lower=min(p,1-p);upper=max(p,1-p)
    need(lower==upper,'control certificate')
    return dict(loss_matrix=[[0,1],[1,0]],policy=[p,1-p],prior=[p,1-p],profile=[Q(0),upper],full_identity=Q(0),representation_gap=upper,critical_order=2)
