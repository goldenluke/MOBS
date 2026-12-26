"""Conservative quantified oracle for the automatic extension.
Deliberately avoids experimental nonlinear `qe` in Z3 4.13.3.
"""
import ctypes as C
from .exact_real_backend import backend,sexpr,value
from .protocol import need


def run(formula,names=(),quantified=False,timeout_ms=2000,witness=False):
    if not quantified:
        from .exact_real_backend import run as qf
        return qf(formula,names,False,timeout_ms,witness)
    need(type(timeout_ms)is int and 10<=timeout_ms<=60000,'timeout milliseconds');z=backend();cfg=z.Z3_mk_config();ctx=z.Z3_mk_context(cfg);z.Z3_del_config(cfg);CB=C.CFUNCTYPE(None,C.c_void_p,C.c_uint);errors=[];cb=CB(lambda c,e:errors.append(e));z.Z3_set_error_handler.argtypes=[C.c_void_p,CB];z.Z3_set_error_handler.restype=None;z.Z3_set_error_handler(ctx,cb)
    try:
        pre=f'(set-option :timeout {timeout_ms}) (set-option :produce-models true) (set-option :pp.decimal false) '+ ' '.join(f'(declare-const {n} Real)' for n in names)+' (assert '+formula+') '
        def ev(s):return z.Z3_eval_smtlib2_string(ctx,s.encode()).decode().strip()
        s=ev(pre+'(check-sat-using (then simplify qe-light nlqsat))');need(not errors and s in ('sat','unsat','unknown'),'quantified backend response')
        if s=='unknown':
            s=ev('(check-sat-using smt)');need(not errors and s in ('sat','unsat','unknown'),'SMT backend response')
        v=None
        if s=='sat' and witness and names:
            txt=ev('(get-value ('+' '.join(names)+'))');need(not errors,'quantified model extraction');items=sexpr(txt);need(len(items)==1 and isinstance(items[0],list),'model shape');d=dict(items[0]);need(set(d)==set(names),'model names');v=[value(d[n]) for n in names]
        return s,v
    finally:z.Z3_del_context(ctx)
