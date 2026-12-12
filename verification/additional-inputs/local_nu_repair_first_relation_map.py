#!/usr/bin/env python3
"""Bounded comparison of the four frozen CP7 first relations with the actual
local nu-repair cone module. This computes a new module map, not Ext dimensions
as an exhaustion argument. The actual topological realization is documented
separately; no index value is inferred.
"""
import ast, hashlib, importlib.util, json, pathlib, sys
from math import comb
sys.dont_write_bytecode = True
ROOT = pathlib.Path(__file__).resolve().parents[2]
REC = pathlib.Path(__file__).resolve().parent
CORE = REC / "c7_a2_minimal_resolution.py"
DRIVER = REC / "m3_absolute_adams_e2.py"
MODEL = REC / "exploratory_cp7_transfer_model_first_invariants.py"
RELATIONS = REC / "CP7_FIRST_RELATION_GENERATORS_EXTRACTED.json"
spec = importlib.util.spec_from_file_location("local_repair_core", CORE)
core = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = core
spec.loader.exec_module(core)
core.configure_algebra("full", 14)
def definitions(path, names):
    tree=ast.parse(path.read_text())
    nodes=[n for n in tree.body if isinstance(n,(ast.ClassDef,ast.FunctionDef)) and n.name in names]
    exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),"exec"),globals())
definitions(DRIVER, {"AdaptedModule", "verify_map"})
definitions(MODEL, {"mul", "ThreeVariableThom"})
one={(0,0,0)}
linear=one|{(0,1,0),(0,0,1)}
twist=mul({(0,0,0),(0,0,2),(2,0,2),(4,0,0)},mul(mul(linear,linear),linear))
global_thom=ThreeVariableThom()
global_module=AdaptedModule(global_thom,14)
def poly_mul(a,b):
    out=set()
    for i,k in a:
        for j,l in b:
            v=(i+j,k+l)
            if v[0]<=4 and v[1]<=7:
                if v in out:out.remove(v)
                else:out.add(v)
    return out
factor={(0,0),(0,2),(2,2),(4,0)}
pair_twist=poly_mul(factor,{(0,0),(0,1),(0,2),(0,3)})
rep_twist=poly_mul(factor,{(0,0),(0,4)})
class LocalModule:
    def __init__(self, repair=False, representative=False, shift=0):
        self.name=("repair-cone" if repair else "representative" if representative else "pair")+" shift"+str(shift)
        self.shift=shift
        self.repair=repair
        self.twist=rep_twist if representative else pair_twist
        lim=6 if representative else 7
        self.basis=sorted([(i,k) for i in range(5) for k in range(lim+1) if 2*(i+k)+shift<=14],key=lambda a:(sum(a),a))
        if repair:self.basis.append("e10")
        self.index={a:i for i,a in enumerate(self.basis)}
        self.degrees=[10 if a=="e10" else 2*sum(a)+shift for a in self.basis]
    def apply(self,n,value):
        if n==0:return value
        if n%2:return 0
        out=0
        for q in core.bits(value):
            a=self.basis[q]
            if a=="e10":continue
            i,k=a
            for wi,wk in self.twist:
                left=n//2-wi-wk
                if left<0:continue
                for di in range(left+1):
                    dk=left-di
                    if di<=i and dk<=k and comb(i,di)%2 and comb(k,dk)%2:
                        b=(i+di+wi,k+dk+wk)
                        if b in self.index:out^=1<<self.index[b]
            if self.repair and n==4 and a==(3,0):out^=1<<self.index["e10"]
        return out
local_thom=LocalModule(repair=True)
local_module=AdaptedModule(local_thom,14)
columns=[]
for old in global_module.keep:
    i,j,k=global_thom.basis[old]
    out=0
    if j==0 and (i,k) in local_thom.index:out^=1<<local_module.index[local_thom.index[(i,k)]]
    if (i,j,k)==(3,2,0):out^=1<<local_module.index[local_thom.index["e10"]]
    columns.append(out)
verify_map(global_module,local_module,columns)
P0,P1=core.resolution(local_module,1,14,"local nu-repair cone")
gens=[j for j,(d,_) in enumerate(P1.gens) if d==14]
data=json.loads(RELATIONS.read_text())
def pull_polynomial(poly):
    out=0
    for mon in poly:
        pos=global_module.index[global_thom.index[tuple(mon)]]
        out^=columns[pos]
    return out
def relation_data(terms):
    v=0
    for degree,poly,op in terms:
        value=pull_polynomial(poly)
        v^=P0.act(P0.lift(degree,value),core.AI[tuple(op)])
    assert P0.apply(v)==0
    lift=P1.lift(14,v)
    mask=sum(int(bool(lift&(1<<P1.index[(j,0)])))<<i for i,j in enumerate(gens))
    return v,lift,mask
images={}
relation_vectors={}
relation_lifts={}
for r in data["P1_degree14_differentials"]:
    v,lift,mask=relation_data([(a["generator_degree"],a["generator_polynomial"],a["operation_Milnor"]) for a in r["differential"]])
    images[str(r["index"])]=mask
    relation_vectors[str(r["index"])]=v
    relation_lifts[str(r["index"])]=lift
def local_value(mon):
    return 1<<local_module.index[local_thom.index[mon]]
det=P0.act(P0.lift(10,local_value((4,1))),core.AI[(4,0,0,0)])
det^=P0.act(P0.lift(12,local_value((4,2))),core.AI[(2,0,0,0)])
assert P0.apply(det)==0
lift=P1.lift(14,det)
det_mask=sum(int(bool(lift&(1<<P1.index[(j,0)])))<<i for i,j in enumerate(gens))
det_lift=lift
diff_lift=relation_lifts["52"]^det_lift
assert P1.apply(diff_lift)==relation_vectors["52"]^det
assert all(core.AD[P1.names[k][1]]>0 for k in core.bits(diff_lift))
shift_rep=LocalModule(representative=True,shift=2)
shift_rep_module=AdaptedModule(shift_rep,14)
quotient_columns=[]
for old in shift_rep_module.keep:
    i,k=shift_rep.basis[old]
    quotient_columns.append(local_value((i,k+1)))
verify_map(shift_rep_module,local_module,quotient_columns)
report={"scope":__doc__,"local_module_basis":[list(a) if isinstance(a,tuple) else a for a in local_thom.basis],
        "local_pair_twist":[list(a) for a in sorted(pair_twist)],"representative_twist":[list(a) for a in sorted(rep_twist)],
        "verified_global_pullback":"x^i y^j t^k U -> delta_(j=0) x^i t^k U + delta_(i,j,k)=(3,2,0) e10",
        "verified_quotient_pullback":"x^i t^k u -> x^i t^(k+1) U",
        "repair_generator":"Sq4(x^3 U) gains e10; Sq^(positive)e10=0",
        "local_Ext1_14_generators":gens,"global_relation_pullback_bitmasks":images,
        "point_clutch_detector_bitmask":det_mask,
        "global_relation_equals_point_detector":{k:v==det_mask for k,v in images.items()},
        "local_P0_generators":[{"index":j,"degree":d,"basis_support":[local_thom.basis[local_module.keep[k]] for k in core.bits(v)]} for j,(d,v) in enumerate(P0.gens)],
        "R52_minus_point_detector_decomposable_witness":[{"P1_generator":P1.names[k][0],"generator_degree":P1.gens[P1.names[k][0]][0],"operation_Milnor":list(core.MON[P1.names[k][1]]),"generator_differential":[[P0.names[l][0],list(core.MON[P0.names[l][1]])] for l in core.bits(P1.gens[P1.names[k][0]][1])]} for k in core.bits(diff_lift)],
        "dependencies":[{"path":str(p.relative_to(ROOT)),"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in (CORE,DRIVER,MODEL,RELATIONS)],
        "self_sha256":hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()}
out=ROOT/"build/auxiliary/LOCAL_NU_REPAIR_FIRST_RELATION_MAP.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps({k:report[k] for k in ("local_Ext1_14_generators","global_relation_pullback_bitmasks","point_clutch_detector_bitmask","global_relation_equals_point_detector")},indent=2))

