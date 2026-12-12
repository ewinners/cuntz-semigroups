#!/usr/bin/env python3
"""Compute the actual x=0 surface residual after the lowest-y primitive.

No elimination or new extension calculation is performed. The literal
cycle R_surface+d(y C121) is divided by y^2, checked in its exact y^8
recipient, and compared with the already settled full cap.
"""
from pathlib import Path
from functools import lru_cache
from math import comb
from collections import Counter
import ast,hashlib,json,resource,signal,time

ROOT=Path(__file__).resolve().parents[2];DIR=Path(__file__).resolve().parent
CHAIN=DIR/'LITERAL_APPEND_LOWEST_Y_EXPLICIT_PRIMARY_PRIMITIVE.json'
PRIMARY=DIR/'LITERAL_APPEND_LOWEST_Y_TARGETED_ADEM_SEARCH.json'
ACTION_DRIVER=Path(__file__).with_name('literal_append_full_auxiliary_boundary_of_C8.py')
ACTION_RECEIPT=DIR/'LITERAL_APPEND_FULL_AUXILIARY_BOUNDARY_OF_C8.json'
EXPECTED={CHAIN:'ef01e4653434d40a3d8f543271179fda9465f88315f4f895c836f96568e5eb9f',
PRIMARY:'745dc9114415e1b146528ba6c7727c62ecac4a84399c6617749e9b08aa959bf9',
ACTION_RECEIPT:'7949225bb07136fe953983d2f85aa7cc9fb263fc8e60b716662381da97e3c062'}
for p,h in EXPECTED.items():assert hashlib.sha256(p.read_bytes()).hexdigest()==h
assert hashlib.sha256(ACTION_DRIVER.read_bytes()).hexdigest()==json.loads(ACTION_RECEIPT.read_text())['driver_sha256']
nodes=[n for n in ast.parse(ACTION_DRIVER.read_text()).body
       if isinstance(n,ast.FunctionDef)and n.name in {'toggle','parity','square','operation_product'}]
for node in nodes:
    if node.name=='square':node.decorator_list=[ast.Call(func=ast.Name(id='lru_cache',ctx=ast.Load()),args=[ast.Constant(8192)],keywords=[])]
exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),str(ACTION_DRIVER),'exec'),globals())

# y factor of the actual surface twist modulo y^10.
SURFACE_FACTOR=((0,0),(2,0),(8,0),(0,4),(2,4),(4,4),(6,4))
# After multiplication by y^2 and division by the source shift,
# (1+y)^2 W_surface=((1+t)^4+y^4) W_D2 modulo y^8.
IDEAL_FACTOR=((0,0),(0,4),(4,0))

@lru_cache(4096)
def y_square(q,mon,ideal):
    y,z,w,t=mon;answer=set();cutoff=8 if ideal else 10
    factor=IDEAL_FACTOR if ideal else SURFACE_FACTOR
    for dy in range(min(y,cutoff-1-y,q)+1):
        if not parity(y,dy):continue
        for cy,ct in factor:
            if y+dy+cy>=cutoff or q<dy+cy+ct:continue
            for a,b,c in square(q-dy-cy-ct,(z,w,t),128):
                if c+ct<123:toggle(answer,(y+dy+cy,a,b,c+ct))
    return frozenset(answer)

def stop(signum,frame):raise TimeoutError('120-second explicit-relative-cycle cap expired')
start=time.monotonic();signal.signal(signal.SIGALRM,stop);signal.alarm(120)
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
report={'scope':__doc__,'surface_degree':122,'relative_degree':120,
 'surface_y_cutoff':10,'relative_y_cutoff':8,'actual_t_cutoff':123,
 'relative_twist':'((1+t)^4+y^4) W_D2, exactly, modulo y^8'}
try:
    source=json.loads(CHAIN.read_text());saved=json.loads(PRIMARY.read_text())
    C={(a['outer_Sq'],a['inner_Sq'],tuple(a['monomial']))for a in source['full_primary_bar_two_chain']}
    p=tuple(map(tuple,saved['primary_polynomial']))
    surface={((122-y-sum(mon),),(y,)+mon)for y in (1,2,3,5)for mon in p}
    boundary=set()
    for a,b,mon in C:
        assert a+b+sum(mon)==121
        ym=(1,)+mon
        for op in operation_product(a,b):toggle(boundary,(op,ym))
        for out in y_square(b,ym,False):toggle(boundary,((a,),out))
    relative=surface^boundary
    assert all(len(op)==1 and mon[0]>=2 for op,mon in relative)
    Z={(op[0],(y-2,z,w,t))for op,(y,z,w,t)in relative}
    assert all(a+sum(mon)==120 for a,mon in Z)
    print(json.dumps({'stage':'relative_cycle','terms':len(Z),
      'by_y':dict(sorted(Counter(mon[0]for a,mon in Z).items())),
      'elapsed_seconds':time.monotonic()-start}),flush=True)
    dZ=set()
    for a,mon in Z:dZ.symmetric_difference_update(y_square(a,mon,True))
    assert not dZ
    # Exact ideal embedding compatibility, checked on every encountered
    # (outer operation,input monomial) in this particular relative cycle.
    for a,(y,z,w,t)in Z:
        embedded={(u-2,v,w0,t0)for u,v,w0,t0 in y_square(a,(y+2,z,w,t),False)}
        assert embedded==y_square(a,(y,z,w,t),True)
    cap=set()
    for a,(y,z,w,t)in Z:
        if y==3:toggle(cap,(a,(z,w,t)))
        if y==7:toggle(cap,(a,(z,w,t+4)))
    expected={(117-sum(mon),mon)for mon in p}
    assert cap==expected
    report.update(status='completed',source_chain_terms=len(C),
      surface_primary_terms=len(surface),relative_bar_one_chain_terms=len(Z),
      relative_by_y_exponent=dict(sorted(Counter(mon[0]for a,mon in Z).items())),
      relative_is_module_cycle=True,exact_ideal_embedding_checked=True,
      cap_image_equals_the_settled_degree117_primary=True,
      relative_bar_one_chain=[{'Sq':a,'monomial':mon}for a,mon in sorted(Z)],
      cap_formula='[y^3]+t^4[y^7], degree minus3',
      lowest_y0_terms=sum(mon[0]==0 for a,mon in Z),
      scope_warning='No Tor class of this relative cycle has been computed. Changing C121 can change it by a Tor2 connecting image. Original x remains separate.')
except(MemoryError,TimeoutError)as exc:
    report.update(status='budget_exhausted',error=type(exc).__name__,message=str(exc))
except AssertionError as exc:
    report.update(status='validation_failed',error=type(exc).__name__,message=str(exc))
    raise
finally:
    signal.alarm(0)
    report.update(elapsed_seconds=time.monotonic()-start,
      peak_resident_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
      cache_info={'capped_action':square.cache_info()._asdict(),'relative_action':y_square.cache_info()._asdict()},
      dependencies=[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                    for p in list(EXPECTED)+[ACTION_DRIVER]],
      driver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    out=ROOT/'build/auxiliary/LITERAL_APPEND_ACTUAL_Y_SQUARED_RELATIVE_CYCLE.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
      **{k:report[k]for k in ['status','relative_bar_one_chain_terms','relative_is_module_cycle',
        'elapsed_seconds','peak_resident_kib']if k in report}},indent=2),flush=True)
