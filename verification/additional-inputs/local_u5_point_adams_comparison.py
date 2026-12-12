#!/usr/bin/env python3
"""New bounded local-U5 pair to point comparison. Full Steenrod Ext only.
The target point group is independently known, but this file asserts neither
permanence nor a hidden-map calculation.
"""
import ast,hashlib,json,pathlib,sys
from math import comb
sys.dont_write_bytecode=True
HERE=pathlib.Path(__file__).resolve()
BASE=HERE.parent/"local_nu_repair_first_relation_map.py"
tree=ast.parse(BASE.read_text());prefix=[]
for n in tree.body:
    if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="local_thom" for t in n.targets):break
    prefix.append(n)
ns={"__file__":str(BASE),"__name__":"local_u5_point_defs"}
exec(compile(ast.Module(body=prefix,type_ignores=[]),str(BASE),"exec"),ns)
globals().update({k:v for k,v in ns.items() if k not in ("__file__","__name__")})
definitions(DRIVER,{"map_profile"})
map_profile=ns["map_profile"]
core.configure_algebra("full",22)
class RestrictedPair(LocalModule):
    def __init__(self,dimension,shift=0):
        super().__init__(shift=shift)
        self.name="local-U5-CP"+str(dimension)+"-shift"+str(shift)
        self.basis=[a for a in self.basis if a[0]<=dimension]
        self.index={a:i for i,a in enumerate(self.basis)}
        self.degrees=[2*sum(a)+shift for a in self.basis]
p2raw=RestrictedPair(2)
pointraw=RestrictedPair(0,4)
p2=AdaptedModule(p2raw,14)
point=AdaptedModule(pointraw,14)
point_to_p2=[]
for old in point.keep:
    _,k=pointraw.basis[old]
    point_to_p2.append(1<<p2.index[p2raw.index[(2,k)]])
verify_map(point,p2,point_to_p2)
RP2=core.resolution(p2,9,22,"local-U5-pair-CP2")
Rpoint=core.resolution(point,9,22,"local-U5-point")
maps=core.comparison(Rpoint,RP2,point_to_p2)
profile=map_profile(Rpoint,RP2,maps,9,22)
def row(res):
    return {f"{s},{13+s}":sum(d==13+s for d,_ in P.gens) for s,P in enumerate(res) if s+13<=22}
def hzero(res):
    return {k:v for k,v in core.h0_products(res,13).items() if int(k.split(",")[1])-int(k.split(",")[0])==13}
report={"scope":__doc__,"source":"P2=(CP2×CP7)^{(V+3)H_t+1−6H_x}",
        "point_target":"Sigma4 CP7^{5H_t−5}","cohomology_point_collapse":"t^k u -> x²t^k U",
        "P2_stem13":row(RP2),"point_stem13":row(Rpoint),
        "P2_h0_stem13":hzero(RP2),"point_h0_stem13":hzero(Rpoint),
        "point_map_stem13":{k:v for k,v in profile.items() if int(k.split(",")[1])-int(k.split(",")[0])==13},
        "driver_sha256":hashlib.sha256(HERE.read_bytes()).hexdigest(),
        "source_driver_sha256":hashlib.sha256(BASE.read_bytes()).hexdigest(),
        "dependencies":[{"path":str(p),"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in (CORE,DRIVER,MODEL)]}
out=ROOT/"research/implantation/LOCAL_U5_POINT_ADAMS_COMPARISON.json"
out.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps({k:v for k,v in report.items() if k in ("P2_stem13","point_stem13","P2_h0_stem13","point_map_stem13")},indent=2))

