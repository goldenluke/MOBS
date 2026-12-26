"""Lossless sufficient-column compression for a fixed empirical count kernel.

If two nonzero count columns are positive multiples, their normalized kernel
columns are positive multiples as well (row totals are fixed). Weighted Bayes
risk is positively homogeneous in a column; summing proportional columns
preserves it for EVERY prior and subset. A decoder on grouped columns is
lifted by repetition. Thus all scalar minimax risks/profiles are preserved.
No inferential claim is made about a data-adaptively compressed alphabet.
"""
from functools import reduce
from math import gcd
from fractions import Fraction as Q
from .protocol import need
from .empirical_contract import q, strict, same, label
from .verify import verify_audit, rational

def compress_counts(C):
    need(isinstance(C,list) and 1<=len(C)<=50 and isinstance(C[0],list) and bool(C[0]),"count dimensions")
    n,m=len(C),len(C[0]);need(n*m<=2_000_000,"uncompressed cell limit")
    need(all(len(r)==m and all(type(v) is int and 0<=v<2**63 for v in r) and sum(r)>0 for r in C),"bad counts")
    groups={};mapping=[]
    for col in zip(*C):
        divisor=reduce(gcd,col)
        if not divisor:mapping.append(-1);continue
        signature=tuple(x//divisor for x in col)
        if signature not in groups:groups[signature]=[len(groups),[0]*n]
        j,counts=groups[signature];mapping.append(j)
        for i,x in enumerate(col):counts[i]+=x
    compressed=[list(r) for r in zip(*(v[1] for v in groups.values()))]
    need(len(compressed[0])<=2000 and n*len(compressed[0])<=100000,"compressed kernel still exceeds Core bounds")
    return compressed,mapping

def _metadata(source):
    if source is None:return None
    strict(source,("dataset","result","sha256","reported_risk"))
    h=source["sha256"];need(isinstance(h,str) and len(h)==64 and all(c in '0123456789abcdef' for c in h),"source hash")
    return dict(dataset=label(source["dataset"]),result=label(source["result"]),sha256=h,reported_risk=q(source["reported_risk"]))

def empirical_count_job(counts,g,s=None,mode="pairs",source=None):
    from .engine import audit
    compressed,_=compress_counts(counts);n=len(counts);g=list(map(q,g));s=[Q(1)]*n if s is None else list(map(q,s));need(len(g)==len(s)==n,"target dimensions")
    K=[[Q(x,sum(r)) for x in r] for r in compressed]
    a=audit(K,g,s,mode=mode)
    job=dict(kind="empirical_count_compression",counts=counts,compressed=compressed,audit=a,source=_metadata(source))
    verify_count_job(job)
    return job

def verify_count_job(job):
    strict(job,("kind","counts","compressed","audit","source"))
    need(job["kind"]=="empirical_count_compression","compression job kind")
    C=job["counts"];compressed,mapping=compress_counts(C);need(compressed==job["compressed"],"compression mismatch")
    a=job["audit"];K=[[Q(x,sum(r)) for x in r] for r in compressed]
    need(a["kind"]=="audit" and same(K,[[rational(v) for v in row] for row in a["K"]]),"compressed kernel mismatch")
    need(rational(a["epsilon"])==0,"count compression is descriptive, not statistical")
    report=verify_audit(a);risk=[rational(v) for v in report["summary"]["risk"]]
    meta=_metadata(job["source"]);delta=None
    if meta is not None:
        v=meta["reported_risk"];delta=max(Q(0),risk[0]-v,v-risk[1])
    # Check full population-of-records decoder lifting by exact arithmetic.
    g=[rational(v) for v in a["g"]];s=[rational(v) for v in a["s"]]
    cert=a["certs"][','.join(map(str,range(len(g))))];d=[rational(v) for v in cert["a"]]
    lift=[d[j] if j>=0 else (min(g)+max(g))/2 for j in mapping]
    U=max(sum(Q(c,total)*abs(x-y) for c,x in zip(row,lift) if c)/z for row,y,z,total in zip(C,g,s,map(sum,C)))
    need(U==risk[1],"lifted decoder upper bound mismatch")
    return dict(**report,original_states=len(C[0]),compressed_states=len(compressed[0]),source=meta,
                reported_risk_distance_to_interval=delta,within_1e_7=None if delta is None else delta<=Q(1,10**7),
                scope="exact equivalence on supplied count kernel only; no sampling or dataset provenance claim")
