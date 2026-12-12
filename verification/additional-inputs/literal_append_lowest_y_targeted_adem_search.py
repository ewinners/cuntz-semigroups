#!/usr/bin/env python3
"""One authorized target-only search for the actual lowest-y kernel recipient.

The recipient has universal factor (1+t)^6 and primary degree121. Exactly
the square/separated-power Adem family is used, with the previously
successful eleven pairs first. Success is a literal finite boundary
certificate. Exhaustion is only failure of this finite family, not full
Ext nonvanishing. No capped-degree117 calculation is repeated.
"""
from pathlib import Path
from functools import lru_cache
from math import comb
import ast,gzip,hashlib,json,resource,signal,time

ROOT=Path(__file__).resolve().parents[2];DIR=Path(__file__).resolve().parent
GEOMETRY=DIR/'LOWEST_ENLARGED_COEFFICIENT_IS_AN_ACTUAL_RELATIVE_KERNEL_RECIPIENT.md'
ACTION_DRIVER=Path(__file__).with_name('literal_append_full_auxiliary_boundary_of_C8.py')
ACTION_RECEIPT=DIR/'LITERAL_APPEND_FULL_AUXILIARY_BOUNDARY_OF_C8.json'
OLD_DRIVER=Path(__file__).with_name('literal_append_targeted_ten_adem_pair_search.py')
OLD_RECEIPT=DIR/'LITERAL_APPEND_TARGETED_TEN_ADEM_PAIR_SEARCH.json'
assert hashlib.sha256(GEOMETRY.read_bytes()).hexdigest()=='629a9910d3f754fbea476c3113aa6232dad4698dfa336bfccd70534989990b5c'
assert hashlib.sha256(ACTION_RECEIPT.read_bytes()).hexdigest()=='7949225bb07136fe953983d2f85aa7cc9fb263fc8e60b716662381da97e3c062'
assert hashlib.sha256(OLD_RECEIPT.read_bytes()).hexdigest()=='948679224f705febf316f626e4e1d54bfef604cf31a6673dc3a3f2a6cdd216e8'
assert hashlib.sha256(ACTION_DRIVER.read_bytes()).hexdigest()==json.loads(ACTION_RECEIPT.read_text())['driver_sha256']
assert hashlib.sha256(OLD_DRIVER.read_bytes()).hexdigest()==json.loads(OLD_RECEIPT.read_text())['driver_sha256']

nodes=[n for n in ast.parse(ACTION_DRIVER.read_text()).body
       if isinstance(n,ast.FunctionDef)and n.name in {'toggle','parity','square'}]
for node in nodes:
    if node.name=='square':node.decorator_list=[ast.Call(func=ast.Name(id='lru_cache',ctx=ast.Load()),args=[ast.Constant(2048)],keywords=[])]
exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),str(ACTION_DRIVER),'exec'),globals())
names={'monomials','dimension','variable_index','functional_column','functional','adem_row','reduce'}
nodes=[n for n in ast.parse(OLD_DRIVER.read_text()).body if isinstance(n,ast.FunctionDef)and n.name in names]
assert {n.name for n in nodes}==names
exec(compile(ast.Module(body=nodes,type_ignores=[]),str(OLD_DRIVER),'exec'),globals())

N=121;POWERS=(1,2,4,8,16,32,64);OFFSETS={};offset=0
for q in POWERS:OFFSETS[q]=offset;offset+=dimension(N-q)
assert offset==22237

@lru_cache(4096)
def ideal_square(q,mon):
    # Multiplication by t^4 changes the full capped twist by (1+t)^4.
    # Degree121 in this recipient embeds through degree125 in the helper,
    # so its computational t^128 cutoff discards no required coefficient.
    z,w,t=mon
    out=square(q,(z,w,t+4),128)
    assert all(v[2]>=4 for v in out)
    return tuple((a,b,c-4)for a,b,c in out)

PRIORITY=((1,1),(2,2),(2,3),(2,7),(2,15),(2,31),(4,4),(4,6),(4,14),(4,30),(8,8))
family={(q,q)for q in POWERS if 2*q<=N}
for i in range(7):
    for j in range(i+2,8):
        if (1<<j)+(1<<i)<=N:family.add((1<<(i+1),(1<<j)-(1<<i)))
assert len(family)==21 and set(PRIORITY)<=family
PAIRS=PRIORITY+tuple(sorted(family-set(PRIORITY)))
MAXROWS=sum(dimension(N-a-b)for a,b in PAIRS)
primary=tuple((z,w,0)for z in range(19)for w in range(97)
              if parity(36-z,z)and parity(192-w,w))
assert len(primary)==143 and max(map(sum,primary))==114

def stop(signum,frame):raise TimeoutError('180-second authorized target-search cap expired')
start=time.monotonic();signal.signal(signal.SIGALRM,stop);signal.alarm(180)
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
pivots={};metadata=[];processed=0;pair_index=0;target_certificate=0
target=0
for mon in primary:target^=functional_column(N-sum(mon),mon)
original_target=target
report={'scope':__doc__,'recipient_degree':N,'universal_auxiliary_factor':6,
 'actual_t_cutoff':123,'helper_t_cutoff':128,'helper_embedding_power':4,
 'global_variable_universe':offset,'allowed_Adem_pairs':PAIRS,
 'priority_pairs':PRIORITY,'maximum_candidate_rows':MAXROWS,
 'time_limit_seconds':180,'address_space_limit_bytes':2*1024**3,
 'initial_target_mask_hex':hex(target),'initial_target_support':target.bit_count(),
 'primary_polynomial':primary}
try:
    boundary=set()
    for mon in primary:boundary.symmetric_difference_update(ideal_square(N-sum(mon),mon))
    assert not boundary
    for pair_index,(a,b)in enumerate(PAIRS):
        for mon in monomials(N-a-b):
            processed+=1;row=adem_row(a,b,mon)
            if not row:continue
            k=len(metadata);metadata.append((a,b,mon))
            row,certificate=reduce(row,1<<k)
            if row:
                p=row.bit_length()-1;pivots[p]=(row,certificate)
                if target and p==target.bit_length()-1:target,target_certificate=reduce(target,target_certificate)
            if not target:break
            if time.monotonic()-start>150:raise TimeoutError('150-second search reserve reached')
        print(json.dumps({'stage':'pair','pair':[a,b],'processed_rows':processed,
          'rank':len(pivots),'target_support':target.bit_count(),
          'elapsed_seconds':time.monotonic()-start}),flush=True)
        if not target:break
    report.update(status='certificate_found'if not target else'authorized_family_exhausted',
      processed_rows=processed,constraint_rank=len(pivots),nonzero_input_rows=len(metadata),
      residual_mask_hex=hex(target),residual_support=target.bit_count(),stopped_pair=PAIRS[pair_index])
    if not target:
        certificate=[];check=0;remaining=target_certificate
        while remaining:
            bit=remaining&-remaining;k=bit.bit_length()-1;remaining^=bit
            a,b,mon=metadata[k];check^=adem_row(a,b,mon)
            certificate.append({'a':a,'b':b,'monomial':mon})
        assert check==original_target
        report.update(certificate_verified=True,zero_Adem_certificate=certificate,
          certificate_rows=len(certificate))
    else:
        assert processed==MAXROWS
        free=target.bit_length()-1;assert free not in pivots
        witness=1<<free
        for p,(row,_)in sorted(pivots.items()):
            if(row&witness).bit_count()%2:witness^=1<<p
        assert all((row&witness).bit_count()%2==0 for row,_ in pivots.values())
        assert(original_target&witness).bit_count()%2==1
        report.update(authorized_family_separating_witness_hex=hex(witness),
          warning='Only the authorized finite relation family is exhausted; full Ext nonvanishing is not established.')
except(MemoryError,TimeoutError)as exc:
    report.update(status='budget_exhausted',error=type(exc).__name__,message=str(exc),
      processed_rows=processed,constraint_rank=len(pivots),nonzero_input_rows=len(metadata),
      residual_mask_hex=hex(target),residual_support=target.bit_count(),stopped_pair=PAIRS[pair_index])
    partial=DIR/'LITERAL_APPEND_LOWEST_Y_PARTIAL_STATE.json.gz'
    with gzip.open(partial,'wt')as f:
        json.dump({'target_hex':hex(target),'target_certificate_hex':hex(target_certificate),
          'metadata':metadata,'pivots':[[p,hex(row),hex(cert)]for p,(row,cert)in pivots.items()],
          'processed_rows':processed,'pair_index':pair_index},f,separators=(',',':'))
    report['partial_state']={'path':str(partial.relative_to(ROOT)),
      'sha256':hashlib.sha256(partial.read_bytes()).hexdigest(),'bytes':partial.stat().st_size}
except AssertionError as exc:
    report.update(status='validation_failed',error=type(exc).__name__,message=str(exc))
    raise
finally:
    signal.alarm(0)
    report.update(elapsed_seconds=time.monotonic()-start,
      peak_resident_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
      cache_info={'full_action':square.cache_info()._asdict(),'recipient_action':ideal_square.cache_info()._asdict(),
                  'functional':functional_column.cache_info()._asdict()},
      dependencies=[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                    for p in(GEOMETRY,ACTION_DRIVER,ACTION_RECEIPT,OLD_DRIVER,OLD_RECEIPT)],
      driver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    out=ROOT/'build/auxiliary/LITERAL_APPEND_LOWEST_Y_TARGETED_ADEM_SEARCH.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
      **{k:report[k]for k in ['status','processed_rows','constraint_rank','residual_support',
        'certificate_rows','elapsed_seconds','peak_resident_kib']if k in report}},indent=2),flush=True)
