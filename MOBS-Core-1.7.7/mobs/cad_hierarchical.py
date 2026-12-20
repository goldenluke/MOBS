"""Finite hierarchical scheduling, Monte Carlo option learning and rational games.
Policies only choose existing, certified CAD commands. No global RL optimality claim.
"""
from fractions import Fraction as Q
from random import Random
from .protocol import canonical, need, MAX_BYTES
from . import cad_adaptive_migration as M, cad_checkpoint as J, cad_supervisor as V, cad_global_budget as B
from .selection_obstruction import solve_game, verify_game

KIND='cad_schedule_minimax'
LEARN_KIND='cad_schedule_learning'


def _q(x):
    need(isinstance(x,(str,int,Q)) and not isinstance(x,bool),'rational cost');v=Q(x);need(v>=0,'nonnegative cost');return v


def costs(action=0,byte=0,failure=1000):
    return J.normalized(dict(action=_q(action),byte=_q(byte),failure=_q(failure)))


def option(order,switch_work=1,restart_work=1000):
    need(isinstance(order,list) and 1<=len(order)<=4 and len(set(order))==len(order) and set(order)<= {'integral','partial','equational','local'},'route order')
    need(type(switch_work)is int and 0<=switch_work<=10**9 and type(restart_work)is int and 1<=restart_work<=10**9,'option threshold')
    return dict(order=order,switch_work=switch_work,restart_work=restart_work)


def _config(models,opt,sl,cap):
    need(opt==option(**opt),'option');by={m['route']:m for m in models};need(len(by)==len(models) and set(opt['order'])==set(by),'option coverage')
    return M.configuration([by[r] for r in opt['order']],slice=sl,max_actions=cap,switch_work=opt['switch_work'],restart_work=opt['restart_work'])


def _bytes(e):
    return len(canonical(e['output']['checkpoint']).encode()) if e['status']=='returned' and e['output']['status']=='paused' else 0


def _cost(history,c):
    need(c==costs(**c),'cost contract');w=sum(e['spent'] for e in history);b=sum(_bytes(e) for e in history)
    done=bool(history and history[-1]['status']=='returned' and history[-1]['output']['result'] and history[-1]['output']['result']['exact'])
    return dict(work=w,actions=len(history),checkpoint_bytes=b,conclusive=done,loss=Q(w)+_q(c['action'])*len(history)+_q(c['byte'])*b+_q(c['failure'])*(not done))


def _spec(instances,options,slices,max_work,max_actions,c):
    need(isinstance(instances,list) and 1<=len(instances)<=32 and isinstance(options,list) and 1<=len(options)<=32 and isinstance(slices,list) and 1<=len(slices)<=32,'catalogue limits')
    need(len({canonical(o) for o in options})==len(options) and len(set(slices))==len(slices) and len(instances)*len(options)*len(slices)<=512,'catalogue coverage cap')
    need(type(max_work)is int and 0<=max_work<=B.MAX_WORK and type(max_actions)is int and 1<=max_actions<=1000,'budget')
    need(all(type(s)is int and 1<=s<=10000 for s in slices) and c==costs(**c),'slices/costs')
    for models in instances:
        for opt in options:_config(models,opt,slices[0],max_actions)


def _matrix(instances,options,slices,max_work,max_actions,c):
    _spec(instances,options,slices,max_work,max_actions,c)
    rows=[]
    for models in instances:
        row=[]
        for opt in options:
            for sl in slices:
                j=M.run_logical(_config(models,opt,sl,max_actions),max_work)
                row.append(_cost(j['history'],c))
        rows.append(row)
    return J.normalized(rows)


def _game(rows,regret,certificate=None):
    need(type(regret)is bool,'regret');K=[[1] for _ in rows];L=[[[v['loss'] for v in row]] for row in rows]
    if certificate is None:g=solve_game(K,L,regret=regret)
    else:g=verify_game(K,L,certificate['policy'],certificate['prior'],regret=regret)
    return J.normalized(g)


def schedule_minimax(instances,options,slices,max_work,max_actions=64,cost=None,regret=False):
    c=costs() if cost is None else cost
    rows=_matrix(instances,options,slices,max_work,max_actions,c);g=_game(rows,regret)
    worst=[max(Q(row[j]['loss'])-(min(Q(v['loss']) for v in row) if regret else 0) for row in rows) for j in range(len(rows[0]))]
    return J.normalized(dict(kind=KIND,instances=instances,options=options,slices=slices,max_work=max_work,max_actions=max_actions,cost=c,regret=regret,rows=rows,game=g,summary=dict(lower=g['lower'],upper=g['upper'],best_deterministic=str(min(worst)),deterministic_index=worst.index(min(worst)),policies=len(worst),certificates=1,exact=int(g['exact']))))


def verify_schedule(job):
    need(set(job)=={'kind','instances','options','slices','max_work','max_actions','cost','regret','rows','game','summary'} and job['kind']==KIND,'schedule job')
    rows=_matrix(*(job[k] for k in ('instances','options','slices','max_work','max_actions','cost')))
    need(rows==job['rows'],'schedule matrix mismatch');g=_game(rows,job['regret'],job['game']);need(g==job['game'],'game mismatch')
    worst=[max(Q(row[j]['loss'])-(min(Q(v['loss']) for v in row) if job['regret'] else 0) for row in rows) for j in range(len(rows[0]))]
    s=dict(lower=g['lower'],upper=g['upper'],best_deterministic=str(min(worst)),deterministic_index=worst.index(min(worst)),policies=len(worst),certificates=1,exact=int(g['exact']))
    need(s==job['summary'],'summary mismatch');return s


def _pick(table,key,n,epsilon,rng):
    # Optimistic unexplored options, then mean-loss minimization. Exact sampling.
    values=table.get(key,{})
    best=min(range(n),key=lambda i:(Q(values[str(i)]['sum'])/values[str(i)]['n'] if str(i) in values else Q(-1),i))
    p=[epsilon/n+(1-epsilon if i==best else 0) for i in range(n)]
    from math import lcm
    d=lcm(*(x.denominator for x in p));u=rng.randrange(d);s=0
    for i,x in enumerate(p):
        s+=int(x*d)
        if u<s:return i,[str(x) for x in p]
    raise AssertionError('sampling')


def _update(table,key,a,loss):
    v=table.setdefault(key,{}).setdefault(str(a),dict(n=0,sum='0'));v['n']+=1;v['sum']=str(Q(v['sum'])+loss)


def _context(history,remaining,cap):
    if not history:return 'initial:'+str(remaining.bit_length())
    e=history[-1];route=M._model(e['command'])['route'];out=e['output'];phase=out['checkpoint']['state']['phase'] if out and out['mode']=='state' else (out['status'] if out else e['status'])
    return canonical([route,phase,remaining.bit_length(),(cap-len(history)).bit_length()])


def _rollout(models,options,slices,max_work,max_actions,c,high,low,epsilon_now,rng):
    # No formula identity in the high-level context: only dimension/budget.
    raw=models[0]['raw'];key=canonical([raw['dimension'],len(raw['quantifiers']),max_work.bit_length()])
    oi,op=_pick(high,key,len(options),epsilon_now,rng);history=[];decisions=[];spent=0
    while True:
        # Test terminal before sampling low option, with arbitrary admissible slice.
        cfg=_config(models,options[oi],slices[0],max_actions);command,reason=M.choose(cfg,history,max_work-spent)
        if command is None:break
        lk=canonical([oi,_context(history,max_work-spent,max_actions)]);si,sp=_pick(low,lk,len(slices),epsilon_now,rng)
        cfg=_config(models,options[oi],slices[si],max_actions);command,reason=M.choose(cfg,history,max_work-spent)
        meter=B.Meter(max_work-spent);out=None;status='returned'
        try:out=V._execute(command,meter)
        except B.BudgetStop:status='budget_exhausted'
        history.append(dict(command=command,reason=reason,status=status,output=out,spent=meter.spent,denied=meter.denied));spent+=meter.spent
        decisions.append(dict(context=lk,slice_index=si,probabilities=sp))
        need(len(canonical(history).encode())<MAX_BYTES//2,'trace cap')
    result=_cost(history,c)
    return key,oi,op,decisions,history,result,reason


def learning(episodes,options,slices,max_work,max_actions=64,cost=None,epsilon='1/5',seed=0,train_count=None):
    """Two-level option learner: high-level macro per episode, low-level slice per boundary.
    Monte Carlo returns, no within-episode update. Frozen evaluation after train_count.
    """
    c=costs() if cost is None else cost;eps=_q(epsilon);need(eps<=1 and type(seed)is int and 0<=seed<2**64,'learning seed/epsilon')
    _spec(episodes,options,slices,max_work,max_actions,c)
    n=len(episodes);train_count=n if train_count is None else train_count;need(type(train_count)is int and 0<=train_count<=n,'training count')
    high={};low={};records=[];rng=Random(seed)
    for i,models in enumerate(episodes):
        training=i<train_count;epsilon_now=eps if training else Q(0)
        key,oi,op,decisions,history,result,reason=_rollout(models,options,slices,max_work,max_actions,c,high,low,epsilon_now,rng)
        if training:
            _update(high,key,oi,result['loss'])
            for t,d in enumerate(decisions):_update(low,d['context'],d['slice_index'],_cost(history[t:],c)['loss'])
        records.append(J.normalized(dict(training=training,option_context=key,option_index=oi,option_probabilities=op,decisions=decisions,history=history,cost=result,stop=reason,model_digest=J.digest([high,low]))))
        need(len(canonical(records).encode())<MAX_BYTES//2,'learning trace cap')
    return J.normalized(dict(kind=LEARN_KIND,episodes=episodes,options=options,slices=slices,max_work=max_work,max_actions=max_actions,cost=c,epsilon=str(eps),seed=seed,train_count=train_count,records=records,model=dict(high=high,low=low),summary=dict(episodes=n,training=train_count,decisions=sum(len(r['decisions']) for r in records),conclusive=sum(r['cost']['conclusive'] for r in records),certificates=1,exact=0)))


def verify_learning(job):
    need(job['kind']==LEARN_KIND,'learning job');fresh=learning(**{k:job[k] for k in ('episodes','options','slices','max_work','max_actions','cost','epsilon','seed','train_count')});need(fresh==job,'learning replay mismatch');return job['summary']


def execute_frozen(job,models,seed=0):
    """Deploy a frozen, replay-verified learned hierarchy on a new logical CAD instance."""
    verify_learning(job);need(type(seed)is int and 0<=seed<2**64,'seed')
    opts=job['options'];slices=job['slices'];w=job['max_work'];a=job['max_actions'];c=job['cost'];_spec([models],opts,slices,w,a,c)
    key,oi,op,decisions,history,result,reason=_rollout(models,opts,slices,w,a,c,job['model']['high'],job['model']['low'],Q(0),Random(seed))
    return J.normalized(dict(training=False,option_context=key,option_index=oi,option_probabilities=op,decisions=decisions,history=history,cost=result,stop=reason,model_digest=J.digest([job['model']['high'],job['model']['low']])))


def verify_frozen(job,models,execution,seed=0):
    need(execute_frozen(job,models,seed)==execution,'frozen execution replay mismatch');return execution['cost']
