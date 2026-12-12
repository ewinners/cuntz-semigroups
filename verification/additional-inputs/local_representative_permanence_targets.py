#!/usr/bin/env python3
"""Bounded full-Steenrod local representative E2 rows in stems 10 and 11,
with h0 maps. This supplies possible differential targets only."""
import ast, contextlib, hashlib, io, json, pathlib, sys
sys.dont_write_bytecode=True
HERE=pathlib.Path(__file__).resolve()
BASE=HERE.parent/"local_nu_repair_first_relation_map.py"
tree=ast.parse(BASE.read_text()); prefix=[]
for n in tree.body:
    if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="local_thom" for t in n.targets):break
    prefix.append(n)
ns={"__file__":str(BASE),"__name__":"local_permanence_defs"}
exec(compile(ast.Module(body=prefix,type_ignores=[]),str(BASE),"exec"),ns)
globals().update({k:v for k,v in ns.items() if k not in ("__file__","__name__")})
core.configure_algebra("full",22)
raw=LocalModule(representative=True)
M=AdaptedModule(raw,12)
definitions(DRIVER,{"map_profile"})
map_profile=ns["map_profile"]
R=core.resolution(M,12,22,"Zloc12")
h0=core.h0_products(R,12)
rows={}
for stem in (10,11):
    rows[str(stem)]={}
    for s in range(min(12,22-stem)+1):
        t=s+stem
        gens=[j for j,(d,_) in enumerate(R[s].gens) if d==t]
        rows[str(stem)][str(s)]={"internal_degree":t,"generator_indices":gens,"dimension":len(gens)}
report={"scope":__doc__,"module":"Zloc actual 12-skeleton, full Steenrod algebra through internal degree22",
        "basis":[raw.basis[j] for j in M.keep],"rows":rows,
        "h0":{key:value for key,value in h0.items() if (lambda s,t:t-s)(*map(int,key.split(","))) in (10,11)},
        "driver_sha256":hashlib.sha256(HERE.read_bytes()).hexdigest(),
        "source_driver_sha256":hashlib.sha256(BASE.read_bytes()).hexdigest(),
        "dependencies":[{"path":str(p),"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in (CORE,DRIVER,MODEL)]}
out=ROOT/"research/implantation/LOCAL_REPRESENTATIVE_PERMANENCE_TARGETS.json"
out.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps({"rows":rows,"h0":report["h0"]},indent=2))

