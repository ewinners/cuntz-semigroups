#!/usr/bin/env python3
"""Recover the literal full-auxiliary degree121 lowest-y primary boundary.

This performs no elimination. It converts the saved finite Adem certificate,
retaining every composite-square homotopy, and checks the actual normalized
bar differential in the ordinary admissible Steenrod basis.
"""
from pathlib import Path
from functools import lru_cache
from math import comb
import ast,hashlib,json,resource,signal,time

ROOT=Path(__file__).resolve().parents[2];DIR=Path(__file__).resolve().parent
CERTIFICATE=DIR/'LITERAL_APPEND_LOWEST_Y_TARGETED_ADEM_SEARCH.json'
GEOMETRY=DIR/'LOWEST_ENLARGED_COEFFICIENT_IS_AN_ACTUAL_RELATIVE_KERNEL_RECIPIENT.md'
ACTION_DRIVER=Path(__file__).with_name('literal_append_full_auxiliary_boundary_of_C8.py')
CONVERTER=Path(__file__).with_name('literal_append_explicit_full_capped_primary_primitive.py')
OLD_RECEIPT=DIR/'LITERAL_APPEND_EXPLICIT_FULL_CAPPED_PRIMARY_PRIMITIVE.json'
EXPECTED={CERTIFICATE:'745dc9114415e1b146528ba6c7727c62ecac4a84399c6617749e9b08aa959bf9',
GEOMETRY:'629a9910d3f754fbea476c3113aa6232dad4698dfa336bfccd70534989990b5c',
OLD_RECEIPT:'725e6f5e9615dd3c9d7c75c2a6c5d1c6816ec88b36875cffde470a2ea1c537c6'}
for p,h in EXPECTED.items():assert hashlib.sha256(p.read_bytes()).hexdigest()==h
old=json.loads(OLD_RECEIPT.read_text())
assert hashlib.sha256(CONVERTER.read_bytes()).hexdigest()==old['driver_sha256']
expected_action=next(q['sha256']for q in old['dependencies']if q['path']==str(ACTION_DRIVER.relative_to(ROOT)))
assert hashlib.sha256(ACTION_DRIVER.read_bytes()).hexdigest()==expected_action
nodes=[n for n in ast.parse(ACTION_DRIVER.read_text()).body
       if isinstance(n,ast.FunctionDef)and n.name in {'toggle','parity','square','operation_product'}]
for node in nodes:
    if node.name=='square':node.decorator_list=[ast.Call(func=ast.Name(id='lru_cache',ctx=ast.Load()),args=[ast.Constant(8192)],keywords=[])]
exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),str(ACTION_DRIVER),'exec'),globals())
names={'literal_row','adem_two_chain','homotopy','power_reduce','boundary'}
nodes=[n for n in ast.parse(CONVERTER.read_text()).body if isinstance(n,ast.FunctionDef)and n.name in names]
assert{n.name for n in nodes}==names
exec(compile(ast.Module(body=nodes,type_ignores=[]),str(CONVERTER),'exec'),globals())

@lru_cache(4096)
def ideal_square(q,mon):
    z,w,t=mon;answer=square(q,(z,w,t+4),128)
    assert all(v[2]>=4 for v in answer)
    return frozenset((a,b,c-4)for a,b,c in answer)

def stop(signum,frame):raise TimeoutError('120-second literal-conversion cap expired')
start=time.monotonic();signal.signal(signal.SIGALRM,stop);signal.alarm(120)
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
report={'scope':__doc__,'primary_degree':121,'universal_auxiliary_factor':6,
        'actual_t_cutoff':123,'helper_t_cutoff':128,'helper_embedding_power':4}
try:
    certificate=json.loads(CERTIFICATE.read_text());assert certificate['status']=='certificate_found'
    target={(121-sum(mon),tuple(mon))for mon in certificate['primary_polynomial']}
    C=set();r0=set();r1=set()
    for n,mon in target:
        C.symmetric_difference_update(homotopy(n,mon));r0.symmetric_difference_update(power_reduce(n,mon))
    for row in certificate['zero_Adem_certificate']:
        a,b=row['a'],row['b'];mon=tuple(row['monomial'])
        C.symmetric_difference_update(adem_two_chain(a,b,mon))
        for n,v in literal_row(a,b,mon):
            C.symmetric_difference_update(homotopy(n,v));r1.symmetric_difference_update(power_reduce(n,v))
    assert r0==r1
    assert boundary(C,True,121)=={((n,),mon)for n,mon in target}
    report.update(status='completed',source_Adem_certificate_rows=len(certificate['zero_Adem_certificate']),
      primary_terms=len(target),full_primary_bar_two_chain_terms=len(C),
      full_literal_primary_boundary_verified=True,
      full_primary_bar_two_chain=[{'outer_Sq':a,'inner_Sq':b,'monomial':mon}for a,b,mon in sorted(C)],
      operation_bounds={'outer_max':max(a for a,b,mon in C),'inner_max':max(b for a,b,mon in C)},
      coefficient_t_max=max(mon[2]for a,b,mon in C),
      scope_warning='Only the lowest-y original-kernel recipient is settled; higher y and x kernel components remain unpaid.')
except(MemoryError,TimeoutError)as exc:
    report.update(status='budget_exhausted',error=type(exc).__name__,message=str(exc))
except AssertionError as exc:
    report.update(status='validation_failed',error=type(exc).__name__,message=str(exc))
    raise
finally:
    signal.alarm(0)
    report.update(elapsed_seconds=time.monotonic()-start,
      peak_resident_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
      dependencies=[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                    for p in list(EXPECTED)+[ACTION_DRIVER,CONVERTER]],
      driver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    out=ROOT/'build/auxiliary/LITERAL_APPEND_LOWEST_Y_EXPLICIT_PRIMARY_PRIMITIVE.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
      **{k:report[k]for k in ['status','full_primary_bar_two_chain_terms',
        'full_literal_primary_boundary_verified','elapsed_seconds','peak_resident_kib']if k in report}},indent=2),flush=True)
