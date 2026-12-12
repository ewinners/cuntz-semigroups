#!/usr/bin/env python3
"""Extract the new stem-twelve torsion gate from the frozen full Ext certificate.

This does not recompute the resolution or assert a spectral-sequence differential.
It checks every composite h-zero map into the eventual free tail and exports the
unique isolated torsion coordinate needed by the separate permanence argument.
"""
from pathlib import Path
import hashlib,json

ROOT=Path(__file__).resolve().parents[2]
source=Path(__file__).with_name('CP7_HIGHER_FILTRATION_EXT_FRONTIER.json')
d=json.loads(source.read_text())
def bits(v):
    while v:
        b=v&-v;yield b.bit_length()-1;v^=b
def apply(v,rows):
    z=0
    for i in bits(v):z^=rows[i]
    return z
def rank(rows):
    piv={}
    for z in rows:
        while z:
            k=z.bit_length()-1
            if k not in piv:piv[k]=z;break
            z^=piv[k]
    return len(piv)
maps={}
for s in range(9):
    e=d['h0_near_stem13'][f'{s},{s+12}']
    maps[s]=[sum(x<<i for i,x in enumerate(r)) for r in e['rows']]
    assert rank(maps[s])==e['rank']
report=[]
for s in range(9):
    rows=[1<<i for i in range(len(maps[s]))]
    for step in range(s,9):rows=[apply(v,maps[step]) for v in rows]
    n=len(maps[s]);r=rank(rows)
    assert n-r==int(s==3)
    report.append({'filtration':s,'dimension':n,'h0_rank':rank(maps[s]),'rank_to_filtration9':r,'kernel_dimension':n-r})
assert maps[3][6]==0
assert all(maps[3][i] for i in range(len(maps[3])) if i!=6)
assert all((v&(1<<6))==0 for v in maps[2])
assert all(d['Ext_near_stem13'].get(f'{s},{s+11}',0)==0 for s in range(5,10))
out=ROOT/'build/auxiliary/CP7_GLOBAL_STEM_TWELVE_H0_TORSION.json'
out.parent.mkdir(parents=True, exist_ok=True)
r={'scope':__doc__,'stem12':report,'torsion':{'bidegree':[3,15],'basis_bitmask':64,'h0_power':1,'not_in_image_of_lower_filtration':True},'infinite_tail_gate':'The degree12 cells give27 free h0 towers; the sphere vanishing line kills the lower even-cell terms for s>=8.','permanence_gate':'Only a possible d2 from (1,14) can hit the isolated torsion target; no differential is evaluated here.','source':{'path':str(source.relative_to(ROOT)),'sha256':hashlib.sha256(source.read_bytes()).hexdigest()},'driver_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
out.write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps({'output':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'torsion':r['torsion'],'rows':report}))
