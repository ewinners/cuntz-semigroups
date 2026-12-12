"""Bounded first-invariant test for the twistor descent obstruction.

This compares the explicit twistor relation with the already accepted primary
relations.  It does not evaluate the ordinary-transfer secondary index.
Only definitions are imported from historical drivers; their outputs are not run.
"""
from pathlib import Path
import ast
import hashlib
import importlib.util
import json
import sys
from math import comb

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
core_path=HERE/'c7_a2_minimal_resolution.py'
spec=importlib.util.spec_from_file_location('twistor_resolution_core',core_path)
core=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=core
spec.loader.exec_module(core)
core.configure_algebra('full',14)

def definitions(path,names):
 tree=ast.parse(path.read_text())
 keep=[node for node in tree.body if isinstance(node,(ast.FunctionDef,ast.ClassDef)) and node.name in names]
 exec(compile(ast.Module(body=keep,type_ignores=[]),str(path),'exec'),globals())

definitions(HERE/'m3_absolute_adams_e2.py',{'AdaptedModule'})
definitions(HERE/'exploratory_cp7_transfer_model_first_invariants.py',{'mul','ThreeVariableThom'})
one={(0,0,0)}
linear=one|{(0,1,0),(0,0,1)}
twist=mul({(0,0,0),(0,0,2),(2,0,2),(4,0,0)},mul(mul(linear,linear),linear))
thom=ThreeVariableThom()
thom.name='Accepted CP7 actual-pair Thom spectrum B'
module=AdaptedModule(thom,14)
P0,P1=core.resolution(module,1,14,'twistor descent comparison')
generators=[j for j,(d,_) in enumerate(P1.gens) if d==14]
parts={
 'primary_x':[(12,[(1,0,0)]),(10,[(2,0,0)]),(8,[(3,0,0)])],
 'primary_y':[(12,[(0,1,0)]),(10,[(0,2,0)]),(8,[(2,1,0)]),
              (6,[(0,4,0),(2,2,0)]),(2,[(2,4,0)])],
 'twistor_descent':[(2,[(2,0,4),(4,0,2)]),
                    (4,[(2,0,3),(2,2,1)]),(8,[(2,0,1)])],
}
out={}
for name,terms in parts.items():
 relation=0
 for op,monomials in terms:
  value=sum(1<<module.index[thom.index[m]] for m in monomials)
  relation^=P0.act(P0.lift(14-op,value),core.AI[(op,0,0,0)])
 assert P0.apply(relation)==0,(name,'not a module relation')
 witness=P1.lift(14,relation)
 out[name]={
  'functional':[int(bool(witness&(1<<P1.index[(j,0)]))) for j in generators],
  'relation_parts':terms,
  'P1_lift_terms':[[g,list(core.MON[a])] for i in core.bits(witness) for g,a in [P1.names[i]]],
 }
report={
 'scope':__doc__,
 'module_dimension':module.dim,
 'Ext_bidegree':[1,14],
 'Ext_dimension':len(generators),
 'generator_indices':generators,
 'results':out,
 'descent_equals_primary_y':out['twistor_descent']['functional']==out['primary_y']['functional'],
 'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 'core_sha256':hashlib.sha256(core_path.read_bytes()).hexdigest(),
}
output_path=ROOT/'build/auxiliary/cp7_twistor_descent_first_invariant.json'
output_path.parent.mkdir(parents=True, exist_ok=True)
output_path.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k] for k in ('module_dimension','Ext_dimension','descent_equals_primary_y')},indent=2))
print(json.dumps({k:v['functional'] for k,v in out.items()},indent=2))
