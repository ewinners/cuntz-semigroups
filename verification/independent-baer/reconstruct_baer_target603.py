"""Fresh positive target603 boundary bank and candidate complete target duals."""
from pathlib import Path
import json,time,hashlib
from baer_scalar_engine import *

OUT=Path(__file__).resolve().parent
START=time.time();D=603;N=Normalizer(D)
dc=[action(n,D-n,j) for n,j in N.coords]
drank=len(eliminate(dc));assert len(N.coords)==1168 and drank==85

def witness(n,r,v):
    row=0
    for k in subsets(r):
        if v+k<177:row ^= 1<<N.index[(n,r-k)]
    return row

w0=witness(256,295,52);w1=witness(512,91,0)
for w in (w0,w1):
    d=0;x=w
    while x:
        b=x&-x;i=b.bit_length()-1;x^=b;d^=dc[i]
    assert not d

piv={};expressions={};records=[];candidates=0
priority=[256,512,513,514,516,520,528,544,576,128,257,258,260,264,272,288,320,384,129,130,132,136,144,160,192,64,32]
totals=priority+[x for x in range(2,604) if x not in priority]
for total in totals:
    e=D-total
    for a in range(1,(2*total-1)//3+1):
        b=total-a
        if not a<2*b:continue
        for j in basis(e):
            candidates+=1;row=N.row(a,b,j);red=row;expr=1<<len(records)
            while red and red.bit_length()-1 in piv:
                bit=red.bit_length()-1;red^=piv[bit];expr^=expressions[bit]
            if not red:continue
            bit=red.bit_length()-1;piv[bit]=red;expressions[bit]=expr
            records.append({'half_a':a,'half_b':b,'coefficient_t':j,'coefficient_v':e-j,
                            'normalized_row_hex':hex(row),'pivot':bit,
                            'echelon_row_hex':hex(red),'echelon_expression_hex':hex(expr)})
            if len(records)==1081:break
        if len(records)==1081:break
    print(json.dumps({'total':total,'rank':len(records),'candidates':candidates,'seconds':round(time.time()-START,2)}),flush=True)
    checkpoint={'completed_selected_total':total,'coords':N.coords,'records':records,'rank':len(records)}
    tmp=OUT/'baer_target603_search_progress.tmp'
    tmp.write_text(json.dumps(checkpoint,separators=(',',':'))+'\n')
    tmp.replace(OUT/'baer_target603_search_progress.json')
    if len(records)==1081:break
assert len(records)==1081,('target rank incomplete',len(records))

extra=dict(piv);x=w1
while x and x.bit_length()-1 in extra:x^=extra[x.bit_length()-1]
assert x;extra[x.bit_length()-1]=x
phi0=dual_separator(extra,w0);assert phi0 is not None
phi1=1<<N.index[(512,3)]
assert all((phi1&row).bit_count()%2==0 for row in piv.values())
assert [((p&w0).bit_count()%2,(p&w1).bit_count()%2) for p in (phi0,phi1)]==[(1,0),(0,1)]

tables=[]
for phi in (phi0,phi1):
    table={}
    for n in range(1,D+1):
        mask=sum(1<<j for j in basis(D-n) if (phi&N.mono(n,j)).bit_count()%2)
        if mask:table[n]=hex(mask)
    tables.append(table)

result={'schema':'fresh-target603-positive-bank-and-dual-candidates-v1',
        'safe_one_bar_dimension':len(N.coords),'differential_rank':drank,
        'kernel_dimension':len(N.coords)-drank,'positive_boundary_rank':len(records),
        'coords':N.coords,'positive_boundary_recipes':records,
        'displayed_witnesses_are_cycles':True,'witness_power_rows_hex':[hex(w0),hex(w1)],
        'power_dual_masks_hex':[hex(phi0),hex(phi1)],'single_square_dual_tables':tables,
        'pairing_matrix':[[1,0],[0,1]],'full_Adem_dual_verification_pending':True,
        'seconds':time.time()-START,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(OUT/'baer_target603_candidate_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['coords','positive_boundary_recipes','single_square_dual_tables','power_dual_masks_hex','witness_power_rows_hex']},indent=2),flush=True)
