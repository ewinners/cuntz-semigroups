#!/usr/bin/env python3
"""New exact d2-target comparisons for the actual nu-repair maps, and
degree-two-cell epsilon comparisons into the local representative spectrum."""
import ast,hashlib,json,pathlib,sys
sys.dont_write_bytecode=True
HERE=pathlib.Path(__file__).resolve()
BASE=HERE.parent/"local_nu_repair_first_relation_map.py"
tree=ast.parse(BASE.read_text());prefix=[]
for n in tree.body:
    if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="local_thom" for t in n.targets):break
    prefix.append(n)
ns={"__file__":str(BASE),"__name__":"repair_d2_defs"}
exec(compile(ast.Module(body=prefix,type_ignores=[]),str(BASE),"exec"),ns)
globals().update({k:v for k,v in ns.items() if k not in ("__file__","__name__")})
core.configure_algebra("full",22)
Mglobal=AdaptedModule(global_thom,14)
rawP=LocalModule(repair=True);MP=AdaptedModule(rawP,14)
rawA=LocalModule(representative=True,shift=2);MA=AdaptedModule(rawA,14)
rawZ=LocalModule(representative=True);MZ=AdaptedModule(rawZ,12)
toP=[]
for old in Mglobal.keep:
    i,j,k=global_thom.basis[old];out=0
    if j==0 and (i,k) in rawP.index:out^=1<<MP.index[rawP.index[(i,k)]]
    if (i,j,k)==(3,2,0):out^=1<<MP.index[rawP.index["e10"]]
    toP.append(out)
qcols=[1<<MP.index[rawP.index[(rawA.basis[old][0],rawA.basis[old][1]+1)]] for old in MA.keep]
verify_map(Mglobal,MP,toP);verify_map(MA,MP,qcols)
RP=core.resolution(MP,10,22,"actual-repair")
RB=core.resolution(Mglobal,4,16,"global-B")
RA=core.resolution(MA,4,16,"Sigma2Z")
RZ=core.resolution(MZ,3,13,"Z")
mapB=core.comparison(RB,RP,toP)
mapA=core.comparison(RA,RP,qcols)
def indices(R,s,t):return [j for j,(d,_) in enumerate(R[s].gens) if d==t]
def rows(source,target,lifts,s,t):
    # Ext(target)->Ext(source).
    sg=indices(source,s,t);tg=indices(target,s,t);out=[]
    for j in tg:
        pos=target[s].index[(j,0)]
        out.append([int(bool(lifts[s][k]&(1<<pos))) for k in sg])
    return out
pgen=indices(RP,3,15);bgen=indices(RB,3,15);agen=indices(RA,3,15)
rowsB=rows(RB,RP,mapB,3,15);rowsA=rows(RA,RP,mapA,3,15)
hP=core.h0_products(RP,13);hB=core.h0_products(RB,13);hA=core.h0_products(RA,13)
def bitsrow(row):return sum(a<<j for j,a in enumerate(row))
def apply_rows(v,m):return core.xor_values(v,[bitsrow(row) for row in m])
def kernel(columns):
    piv={};basis=[]
    for j,out in enumerate(columns):
        v=out;w=1<<j
        while v:
            p=v.bit_length()-1
            if p not in piv:piv[p]=(v,w);break
            pv,pw=piv[p];v^=pv;w^=pw
        if not v:basis.append(w)
    return basis
iterated=[]
for j in range(len(pgen)):
    v=1<<j
    for s in range(3,9):v=apply_rows(v,hP[f"{s},{s+12}"]["rows"])
    iterated.append(v)
torsion=kernel(iterated)
tor_images=[{"source_mask":v,"global_mask":apply_rows(v,rowsB),"local_mask":apply_rows(v,rowsA)} for v in torsion]
class Sphere2:
    name="S2";dim=1;degrees=[2]
    action=[[int(a==0) for a in range(core.NA)]]
    def act(self,v,a):return v if a==0 else 0
S=Sphere2();RS=core.resolution(S,3,13,"S2")
epsilon=[]
for mon in ((1,0),(0,1)):
    cols=[int(rawZ.basis[old]==mon) for old in MZ.keep]
    verify_map(MZ,S,cols)
    comparison=core.comparison(RZ,RS,cols)
    rr=rows(RZ,RS,comparison,3,13)
    assert len(rr)==1
    epsilon.append({"cell":list(mon),"row":rr[0]})
report={"scope":__doc__,
        "repair_target_generator_indices":pgen,"global_target_generator_indices":bgen,"shifted_local_target_generator_indices":agen,
        "repair_to_global_target_rows":rowsB,"repair_to_shifted_local_target_rows":rowsA,
        "repair_h0_from_filtration3":[hP[f"{s},{s+12}"] for s in range(3,9)],
        "repair_filtration3_h0_torsion_basis_and_images":tor_images,
        "global_h0_filtration3":hB["3,15"],"shifted_local_h0_filtration3":hA["3,15"],
        "degree2_epsilon_images":epsilon,
        "driver_sha256":hashlib.sha256(HERE.read_bytes()).hexdigest(),
        "source_driver_sha256":hashlib.sha256(BASE.read_bytes()).hexdigest(),
        "dependencies":[{"path":str(p.relative_to(ROOT)),"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in (CORE,DRIVER,MODEL)]}
out=ROOT/"build/auxiliary/LOCAL_REPAIR_D2_TARGET_NATURALITY.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps({k:report[k] for k in ("repair_target_generator_indices","global_target_generator_indices","shifted_local_target_generator_indices","repair_filtration3_h0_torsion_basis_and_images","degree2_epsilon_images")},indent=2))

