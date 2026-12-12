#!/usr/bin/env python3
"""The actual t=x Thom inclusion Zdiag -> Zloc on the first Adams row.
This is a bounded module comparison and makes no diagonal realization claim."""
import ast,hashlib,json,pathlib,sys
sys.dont_write_bytecode=True
HERE=pathlib.Path(__file__).resolve()
BASE=HERE.parent/"local_nu_repair_first_relation_map.py"
tree=ast.parse(BASE.read_text());prefix=[]
for n in tree.body:
    if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="local_thom" for t in n.targets):break
    prefix.append(n)
ns={"__file__":str(BASE),"__name__":"local_diag_defs"}
exec(compile(ast.Module(body=prefix,type_ignores=[]),str(BASE),"exec"),ns)
globals().update({k:v for k,v in ns.items() if k not in ("__file__","__name__","__doc__")})
class Diagonal:
    name="CP4^(H(V-2))"
    basis=list(range(5));degrees=[0,2,4,6,8];index={i:i for i in range(5)}
    def apply(self,n,value):
        if n==0:return value
        if n%2:return 0
        out=0
        for i in core.bits(value):
            for w in (0,2,4):
                j=n//2-w
                if 0<=j<=i and comb(i,j)%2 and i+j+w<=4:out^=1<<(i+j+w)
        return out
rawZ=LocalModule(representative=True);rawD=Diagonal()
Z=AdaptedModule(rawZ,12);D=AdaptedModule(rawD,12)
columns=[(1<<(sum(rawZ.basis[j])) if sum(rawZ.basis[j])<=4 else 0) for j in Z.keep]
verify_map(Z,D,columns)
RZ=core.resolution(Z,1,12,"Zloc");RD=core.resolution(D,1,12,"Zdiag")
cmp=core.comparison(RZ,RD,columns)
zg=[j for j,(d,_) in enumerate(RZ[1].gens) if d==12]
dg=[j for j,(d,_) in enumerate(RD[1].gens) if d==12]
rows=[]
for j in dg:
    pos=RD[1].index[(j,0)]
    rows.append([int(bool(cmp[1][k]&(1<<pos))) for k in zg])
report={"scope":__doc__,"cohomology_map":"x^i t^j U -> x^(i+j) Udiag, zero above x^4",
        "diagonal_twist":"1+x^2+x^4","local_generator_indices":zg,"diagonal_generator_indices":dg,
        "diagonal_to_local_first_rows":rows,
        "diagonal_P0":[{"degree":d,"support":[rawD.basis[D.keep[k]] for k in core.bits(v)]} for d,v in RD[0].gens],
        "diagonal_P1_degree12":[{"index":j,"terms":[[RD[0].names[k][0],list(core.MON[RD[0].names[k][1]])] for k in core.bits(RD[1].gens[j][1])]} for j in dg],
        "driver_sha256":hashlib.sha256(HERE.read_bytes()).hexdigest(),
        "source_driver_sha256":hashlib.sha256(BASE.read_bytes()).hexdigest(),
        "dependencies":[{"path":str(p),"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in (CORE,DRIVER,MODEL)]}
out=ROOT/"research/implantation/LOCAL_DIAGONAL_FIRST_RELATION_MAP.json"
out.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))

