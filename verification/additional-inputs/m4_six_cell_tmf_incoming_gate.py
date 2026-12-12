#!/usr/bin/env python3
"""Only the six-cell A(2) incoming-source and target check for the tmf d2 gate."""
from pathlib import Path
from math import comb
import importlib.util
import hashlib
import json
import sys
import time
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
DRIVER=Path(__file__).with_name("repeated_line_boundary_primary_functionals.py")
spec=importlib.util.spec_from_file_location("m4_six_cell_tmf_defs",DRIVER)
driver=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=driver
spec.loader.exec_module(driver)
core,defs=driver.core,driver.defs
start=time.monotonic()
TMAX,SMAX=15,3
core.configure_algebra("a2",TMAX)
def choose(n,k):
    if k<0:return 0
    if n>=0:return comb(n,k) if k<=n else 0
    return (-1)**k*comb(k-n-1,k)
class SixCells:
    degrees=[2*j for j in range(6)]
    def __init__(self,k):
        self.k=k
        self.name=f"Six-cell projective Thom A(2)-module, line exponent{k}"
    def apply(self,q,v):
        if q%2:return 0
        j=q//2
        return sum(1<<(d+j) for d in core.bits(v)
                   if d+j<=5 and choose(d+self.k,j)%2)
D=defs.AdaptedModule(SixCells(1),10)
P=defs.AdaptedModule(SixCells(-3),10)
assert D.degrees==P.degrees and D.action==P.action
R=core.resolution(P,SMAX,TMAX,"six-cell tmf incoming gate only")
def dimension(s,t):return sum(d==t for d,v in R[s].gens)
report={
    "scope":__doc__,
    "algebra":"A(2), all64 Milnor monomials; resolution internal cutoff15",
    "actual_interpretation":"Change of rings for tmf smash the String-equivalent six-cell Thom spectrum",
    "range":{"smax":SMAX,"tmax":TMAX},
    "six_cell_module_dimension":P.dim,
    "A2_module_identity_between_actual_diagonal_and_negative_three_Thom":True,
    "source_1_14":dimension(1,14),
    "target_3_15":dimension(3,15),
    "other_possible_incoming_0_13":dimension(0,13),
    "low_Ext":{f"{s},{t}":dimension(s,t) for s in range(SMAX+1)
               for t in range(TMAX+1) if dimension(s,t)},
    "selected_generators":[
        {"s":s,"t":d,"index":j,
         "differential":[[R[s-1].names[k][0],list(core.MON[R[s-1].names[k][1]])]
                          for k in core.bits(v)]}
        for s in (1,3) for j,(d,v) in enumerate(R[s].gens)
        if (s,d) in ((1,14),(3,15))
    ],
    "normalization":"Both unit images are nonzero by the checked commuting map into tmf smash B4. The incoming source is one-dimensional. The target is two-dimensional: beta denotes the specified unit/epsilon image, and no uniqueness of the target group is assumed.",
    "dependencies":[{"path":str(p.relative_to(ROOT)),"sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
                    for p in (DRIVER,defs.CORE,defs.ADAPTOR,Path(__file__))],
    "elapsed_seconds":time.monotonic()-start,
}
out=ROOT/"build/auxiliary/M4_SIX_CELL_TMF_INCOMING_GATE.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps({"path":str(out),"sha256":hashlib.sha256(out.read_bytes()).hexdigest(),
                  "source_1_14":report["source_1_14"],"target_3_15":report["target_3_15"],
                  "other_incoming_0_13":report["other_possible_incoming_0_13"],
                  "elapsed_seconds":report["elapsed_seconds"]},indent=2))
