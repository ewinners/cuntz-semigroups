#!/usr/bin/env python3
"""New bounded restriction maps for supported U5 pair families. These are
Steenrod/Ext comparisons only; no actual U5 family value or permanence is inferred.
"""
import ast,contextlib,hashlib,io,json,pathlib,sys
sys.dont_write_bytecode=True
HERE=pathlib.Path(__file__).resolve()
BASE=HERE.parent/"local_nu_repair_first_relation_map.py"
tree=ast.parse(BASE.read_text())
prefix=[]
for n in tree.body:
    if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="local_thom" for t in n.targets):break
    prefix.append(n)
ns={"__file__":str(BASE),"__name__":"local_u5_bounded_defs"}
exec(compile(ast.Module(body=prefix,type_ignores=[]),str(BASE),"exec"),ns)
globals().update({k:v for k,v in ns.items() if k not in ("__file__","__name__")})
class RestrictedPair(LocalModule):
    def __init__(self,base_dimension):
        super().__init__()
        self.name="local-pair-CP"+str(base_dimension)
        self.basis=[a for a in self.basis if a[0]<=base_dimension]
        self.index={a:i for i,a in enumerate(self.basis)}
        self.degrees=[2*sum(a) for a in self.basis]
data=json.loads(RELATIONS.read_text())
reports={}
for dimension in (4,2):
    raw=RestrictedPair(dimension)
    module=AdaptedModule(raw,14)
    columns=[]
    for old in global_module.keep:
        i,j,k=global_thom.basis[old]
        columns.append((1<<module.index[raw.index[(i,k)]]) if j==0 and (i,k) in raw.index else 0)
    verify_map(global_module,module,columns)
    P0,P1=core.resolution(module,1,14,"supported-U5-CP"+str(dimension))
    gens=[j for j,(d,_) in enumerate(P1.gens) if d==14]
    images={}
    for relation in data["P1_degree14_differentials"]:
        v=0
        for term in relation["differential"]:
            value=0
            for mon in term["generator_polynomial"]:
                pos=global_module.index[global_thom.index[tuple(mon)]]
                value^=columns[pos]
            v^=P0.act(P0.lift(term["generator_degree"],value),core.AI[tuple(term["operation_Milnor"])])
        assert P0.apply(v)==0
        lift=P1.lift(14,v)
        images[str(relation["index"])]=sum(int(bool(lift&(1<<P1.index[(j,0)])))<<i for i,j in enumerate(gens))
    reports[str(dimension)]={"P1_degree14_generators":gens,"global_relation_pullback_bitmasks":images,
        "P0_generators":[{"index":j,"degree":d,"support":[raw.basis[module.keep[k]] for k in core.bits(v)]} for j,(d,v) in enumerate(P0.gens)],
        "P1_degree14_differentials":[{"index":j,"terms":[[P0.names[k][0],list(core.MON[P0.names[k][1]])] for k in core.bits(P1.gens[j][1])]} for j in gens]}
out=ROOT/"research/implantation/LOCAL_U5_PAIR_FIRST_RELATION_RESTRICTIONS.json"
report={"scope":__doc__,"reports":reports,"driver_sha256":hashlib.sha256(HERE.read_bytes()).hexdigest(),
        "source_driver_sha256":hashlib.sha256(BASE.read_bytes()).hexdigest()}
out.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps({k:{p:v for p,v in a.items() if p in ("P1_degree14_generators","global_relation_pullback_bitmasks")} for k,a in reports.items()},indent=2))

