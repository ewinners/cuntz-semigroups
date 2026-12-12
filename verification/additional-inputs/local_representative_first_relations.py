#!/usr/bin/env python3
"""New local representative first relations, point detector, and repaired-pair
quotient comparison. The output is exact bounded Steenrod/Ext algebra, not a
permanence assertion for the extra kernel coordinate.
"""
import ast,hashlib,json,pathlib,sys
sys.dont_write_bytecode=True
HERE=pathlib.Path(__file__).resolve()
BASE=HERE.parent/"local_nu_repair_first_relation_map.py"
tree=ast.parse(BASE.read_text());nodes=[]
for n in tree.body:
    if isinstance(n,ast.Expr) and isinstance(n.value,ast.Call):
        f=n.value.func
        if isinstance(f,ast.Attribute) and isinstance(f.value,ast.Name) and f.value.id=="out" and f.attr=="write_text":continue
        if isinstance(f,ast.Name) and f.id=="print":continue
    nodes.append(n)
ns={"__file__":str(BASE),"__name__":"local_representation_first_relations"}
exec(compile(ast.Module(body=nodes,type_ignores=[]),str(BASE),"exec"),ns)
core=ns["core"];AdaptedModule=ns["AdaptedModule"];LocalModule=ns["LocalModule"]
ROOT=ns["ROOT"]
class RepModule(LocalModule):
    def __init__(self,point=False):
        shift=8 if point else 0
        super().__init__(representative=True,shift=shift)
        self.name="representative-point" if point else "local-representative"
        self.basis=[a for a in self.basis if 2*sum(a)+shift<=12 and (not point or a[0]==0)]
        self.index={a:i for i,a in enumerate(self.basis)}
        self.degrees=[2*sum(a)+shift for a in self.basis]
raw=RepModule();point_raw=RepModule(True)
M=AdaptedModule(raw,12);Q=AdaptedModule(point_raw,12)
columns=[1<<M.index[raw.index[(4,point_raw.basis[old][1])]] for old in Q.keep]
ns["verify_map"](Q,M,columns)
RM=core.resolution(M,1,12,"local-representative")
RQ=core.resolution(Q,1,12,"representative-point")
maps=core.comparison(RQ,RM,columns)
mg=[j for j,(d,_) in enumerate(RM[1].gens) if d==12]
qg=[j for j,(d,_) in enumerate(RQ[1].gens) if d==12]
point_rows=[]
for j in mg:
    pos=RM[1].index[(j,0)]
    point_rows.append([int(bool(maps[1][k]&(1<<pos))) for k in qg])
Rshift=core.resolution(ns["shift_rep_module"],1,14,"shifted-representative")
Rrepair=[ns["P0"],ns["P1"]]
qmaps=core.comparison(Rshift,Rrepair,ns["quotient_columns"])
sg=[j for j,(d,_) in enumerate(Rshift[1].gens) if d==14]
repair_g=ns["gens"]
quotient_rows=[]
for j in repair_g:
    pos=Rrepair[1].index[(j,0)]
    quotient_rows.append([int(bool(qmaps[1][k]&(1<<pos))) for k in sg])
report={"scope":__doc__,
        "representative_P0":[{"index":j,"degree":d,"support":[raw.basis[M.keep[k]] for k in core.bits(v)]} for j,(d,v) in enumerate(RM[0].gens)],
        "representative_P1_degree12":[{"index":j,"terms":[[RM[0].names[k][0],list(core.MON[RM[0].names[k][1]])] for k in core.bits(RM[1].gens[j][1])]} for j in mg],
        "point_generator_indices":qg,"point_restriction_rows":point_rows,
        "repair_generator_indices":repair_g,"shifted_representative_generator_indices":sg,
        "repair_to_representative_rows":quotient_rows,
        "driver_sha256":hashlib.sha256(HERE.read_bytes()).hexdigest(),
        "source_driver_sha256":hashlib.sha256(BASE.read_bytes()).hexdigest(),
        "dependencies":ns["report"]["dependencies"]}
out=ROOT/"build/auxiliary/LOCAL_REPRESENTATIVE_FIRST_RELATIONS_AND_POINT_MAP.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps({k:report[k] for k in ("representative_P1_degree12","point_restriction_rows","repair_to_representative_rows")},indent=2))

