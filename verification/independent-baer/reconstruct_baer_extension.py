"""Fresh affine first-cocycle fit for the fully specified Baer E4+N4 module.

The output is a candidate until a separate original-coordinate adjoint checker
has verified every proper Adem relation.  A partial fitted bank is never
promoted to an all-source conclusion.
"""
from pathlib import Path
import json,time,hashlib
from baer_scalar_engine import *
from baer_adjoint_verification import transpose,check_relations

OUT=Path(__file__).resolve().parent
START=time.time();D=607
target=json.loads((OUT/'baer_target603_candidate_certificate.json').read_text())
target_checks=[]
for table in target['single_square_dual_tables']:
    check=check_relations(603,transpose(table,603))
    target_checks.append(check)
    assert check['all_pairs_pass'],check
print('Both full target cocycles passed',target_checks,flush=True)
(OUT/'baer_target603_dual_receipt.json').write_text(json.dumps({'passed':True,'target_checks':target_checks,'target_dimension_upper_bound':2,'independent_displayed_cycles':2},indent=2)+'\n')

phi_table={int(k):int(v,16) for k,v in target['single_square_dual_tables'][0].items()}
N=Normalizer(D);ncoords=len(N.coords);LOW=(1<<ncoords)-1;RHS=1<<ncoords
assert ncoords==1144

def phi(n,m):return (phi_table.get(n,0)&m).bit_count()%2

cache={}
def mono(n,j):
    if not n:return 0
    key=(n,j)
    if key in cache:return cache[key]
    if n&(n-1)==0:out=1<<N.index[(n,j)]
    else:
        a=n&-n;b=n-a;e=D-n
        assert choose(b-1,a)
        out=poly(a,action(b,e,j))
        if phi(a,cross(b,e,1<<j)):out ^= RHS
        for k in range(1,a//2+1):
            if choose(b-k-1,a-2*k):
                out ^= poly(n-k,action(k,e,j))
                if phi(n-k,cross(k,e,1<<j)):out ^= RHS
    cache[key]=out
    return out

def poly(n,m):
    out=0
    while m:
        z=m&-m;j=z.bit_length()-1;m^=z;out ^= mono(n,j)
    return out

def affine_row(a,b,j):
    e=D-a-b
    out=poly(a,action(b,e,j))
    if phi(a,cross(b,e,1<<j)):out ^= RHS
    for k in range(a//2+1):
        if choose(b-k-1,a-2*k):
            out ^= poly(a+b-k,action(k,e,j))
            if phi(a+b-k,cross(k,e,1<<j)):out ^= RHS
    return out

piv={};records=[];candidates=0
priority=[256,512,513,514,516,520,528,544,576,128,257,258,260,264,272,288,320,384,129,130,132,136,144,160,192,64,32]
for total in priority+[t for t in range(2,D+1) if t not in priority]:
    e=D-total
    for a in range(1,(2*total-1)//3+1):
        b=total-a
        if not a<2*b:continue
        for j in basis(e):
            candidates+=1;row=affine_row(a,b,j);reduced=row
            while reduced&LOW and (reduced&LOW).bit_length()-1 in piv:
                reduced ^= piv[(reduced&LOW).bit_length()-1]
            if not reduced&LOW:
                if reduced:
                    bad={'passed':False,'reason':'inconsistent affine cochain relation','half_a':a,'half_b':b,'coefficient_t':j,'coefficient_v':e-j,'rank':len(piv)}
                    (OUT/'baer_extension_fit_failure.json').write_text(json.dumps(bad,indent=2)+'\n')
                    raise AssertionError(bad)
                continue
            bit=(reduced&LOW).bit_length()-1;piv[bit]=reduced
            records.append({'half_a':a,'half_b':b,'coefficient_t':j,'coefficient_v':e-j,'affine_normalized_row_hex':hex(row),'pivot':bit,'echelon_row_hex':hex(reduced)})
            if len(piv)==1058:break
        if len(piv)==1058:break
    print(json.dumps({'stage':'Baer lower fit','total':total,'rank':len(piv),'candidates':candidates,'seconds':round(time.time()-START,2)}),flush=True)
    tmp=OUT/'baer_extension_fit_progress.tmp'
    tmp.write_text(json.dumps({'rank':len(piv),'coords':N.coords,'records':records},separators=(',',':'))+'\n')
    tmp.replace(OUT/'baer_extension_fit_progress.json')
    if len(piv)==1058:break
assert len(piv)==1058

lower=0
for b,row in sorted(piv.items()):
    wanted=int(bool(row&RHS))
    if (lower&(row&LOW)).bit_count()%2!=wanted:lower ^= 1<<b
assert all((lower&(row&LOW)).bit_count()%2==int(bool(row&RHS)) for row in piv.values())
table={}
for n in range(1,D+1):
    mask=0
    for j in basis(D-n):
        m=mono(n,j)
        if ((lower&(m&LOW)).bit_count()+int(bool(m&RHS)))%2:mask |= 1<<j
    if mask:table[n]=hex(mask)

cross_adj=transpose(phi_table,603,selector=116,shift=4)
check=check_relations(D,transpose(table,D),cross_adj)
assert check['all_pairs_pass'],check
second=check_relations(D,{},transpose(target['single_square_dual_tables'][1],603,selector=116,shift=4))
assert second['all_pairs_pass'],second
payload={'schema':'fresh-baer-e4-n4-complete-target-dual-extension-v1','passed':True,
         'target_checks':target_checks,'first_target_Baer_check':check,'second_target_Baer_check':second,
         'lower_power_coordinates':ncoords,'fitted_independent_equations':len(piv),
         'lower_power_values_hex':hex(lower),'lower_single_square_table':table,
         'upper_single_square_tables':target['single_square_dual_tables'],
         'nonzero_lower_single_square_degrees':len(table),'lower_single_square_coefficient_terms':sum(int(v,16).bit_count() for v in table.values()),
         'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'action_source_sha256':hashlib.sha256((OUT/'baer_scalar_engine.py').read_bytes()).hexdigest(),
         'adjoint_checker_sha256':hashlib.sha256((OUT/'baer_adjoint_verification.py').read_bytes()).hexdigest(),
         'seconds':time.time()-START,
         'scope':'Both target603 complete first-cocycle classes extend to the specified two-cell Baer module. With independent target dimension2 positive-bank proof, the full scalar Tor2 degree607 to Tor1 degree603 connecting map is zero. No physical-gauge exhaustion or frozen historical41-degree table identity is claimed.'}
tmp=OUT/'baer_extension_fresh_certificate.tmp';tmp.write_text(json.dumps(payload,indent=2)+'\n');tmp.replace(OUT/'baer_extension_fresh_certificate.json')
print(json.dumps({k:v for k,v in payload.items() if k not in ['lower_power_values_hex','lower_single_square_table','upper_single_square_tables']},indent=2),flush=True)
