"""Bounded comparison of fixed-representative paths into the actual pair group.

Only Ext rows (1,14) and (2,15) are computed; no claim about permanence,
secondary values or an actual quotient presentation is made.
"""
from pathlib import Path
import ast,importlib.util,sys,json,hashlib
from math import comb
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('fixed_path_comparison_driver',HERE/'m3_absolute_adams_e2.py')
driver=importlib.util.module_from_spec(spec);sys.modules[spec.name]=driver;spec.loader.exec_module(driver)
core=driver.core;core.configure_algebra('full',15)
model=HERE/'exploratory_cp7_transfer_model_first_invariants.py'
tree=ast.parse(model.read_text());nodes=[]
for node in tree.body:
 if isinstance(node,ast.FunctionDef) and node.name=='mul':nodes.append(node)
 if isinstance(node,ast.ClassDef) and node.name=='ThreeVariableThom':nodes.append(node)
 if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ('one','linear','cube','twist') for t in node.targets):nodes.append(node)
ns={'core':core,'comb':comb};exec(compile(ast.Module(body=nodes,type_ignores=[]),str(model),'exec'),ns)
bthom=ns['ThreeVariableThom']();B=driver.AdaptedModule(bthom,15)
athom=driver.thom.ThomModule('A7',5,7,0,tuple((i,j) for i in (0,4) for j in range(4)))
A=driver.AdaptedModule(athom,15)
columns=[]
for old in B.keep:
 i,j,k=bthom.basis[old]
 columns.append((1<<A.index[athom.index[(i,j)]]) if k==0 else 0)
driver.verify_map(B,A,columns)
RB=core.resolution(B,2,15,'pair B')
RA=core.resolution(A,2,15,'fixed A7')
maps=core.comparison(RB,RA,columns)
profile=driver.map_profile(RB,RA,maps,2,15)
report={'scope':__doc__,'rows':{k:profile[k] for k in ('1,14','2,15')},
 'source_hashes':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in (model,HERE/'m3_absolute_adams_e2.py',driver.CORE_PATH)},
 'self_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report['rows'],indent=2))
