"""Conditional Hopf-product feasibility only; the geometric model is under audit.

Enumerates ALL A-linear functionals to spheres in degrees6,10,12 and computes
their sigma,nu,eta first-invariant images. No functional is presumed geometric.
"""
from pathlib import Path
import importlib.util
import json
import sys

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("conditional_transfer",HERE/"exploratory_cp7_transfer_model_first_invariants.py")
data=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=data
spec.loader.exec_module(data)
core=data.core
driver=data.driver
module=data.module
P0,P1=data.P0,data.P1

class SphereModule:
    def __init__(self,degree):
        self.degrees=[degree]
        self.dim=1
        self.action=[[int(a==0) for a in range(core.NA)]]
    def act(self,value,operation):
        return value if operation==0 else 0

results={}
for degree,hopf in ((6,"sigma"),(10,"nu"),(12,"eta")):
    sphere=SphereModule(degree)
    res=core.resolution(sphere,1,14,hopf)
    primitive_gens=[j for j,(d,_) in enumerate(P0.gens) if d==degree]
    rows=[]
    for generator in primitive_gens:
        bit=1<<P0.index[(generator,0)]
        columns=[int(bool(P0.lift(degree,1<<j)&bit)) if d==degree else 0
                 for j,d in enumerate(module.degrees)]
        driver.verify_map(module,sphere,columns)
        maps=core.comparison([P0,P1],res,columns)
        profile=driver.map_profile([P0,P1],res,maps,1,14)["1,14"]
        assert profile["domain_dimension"]==1
        image=profile["row_bitmasks"][0]
        rows.append({"primitive_generator":generator,
                     "functional_support":[list(data.thom.basis[module.keep[j]])
                                           for j,c in enumerate(columns) if c],
                     "image":[(image>>j)&1 for j in range(len(data.generators))],
                     "Lx":(image>>3)&1,"Ly":(image>>1)&1})
    results[hopf]={"sphere_degree":degree,"primitive_dimension":len(rows),"rows":rows}
out=Path(__file__).with_suffix(".json")
out.write_text(json.dumps({"scope":__doc__,"results":results},indent=2)+"\n")
print(json.dumps(results,indent=2))
