#!/usr/bin/env python3
"""Exploratory full-Steenrod input for the multiplicity-one CP4 stable over-model pair model.

This is bounded algebra. The actual-to-stable rank-four comparison, first-Hopf
normalization, and origin value are separate gates, under independent review.
No class is declared permanent and no section conclusion follows from this file.
The first-stratum stabilization is only seventeen-connected over an eighteen-
dimensional base. This spectrum is not asserted to parametrize every stable
class by an actual pair. Only a necessary primary condition is being explored.
"""
from pathlib import Path
import ast, hashlib, importlib.util, json, sys, time
from math import comb

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
CORE = Path(__file__).with_name('c7_a2_minimal_resolution.py')
ADAPTOR = Path(__file__).with_name('m3_absolute_adams_e2.py')
spec = importlib.util.spec_from_file_location('m1_cp4_adams_core', CORE)
core = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = core
spec.loader.exec_module(core)
TOP, TMAX, SMAX = 12, 22, 11
core.configure_algebra('full', TMAX)
nodes = [n for n in ast.parse(ADAPTOR.read_text()).body
         if isinstance(n, (ast.ClassDef, ast.FunctionDef))
         and n.name in {'AdaptedModule', 'verify_map', 'map_profile'}]
exec(compile(ast.Module(body=nodes, type_ignores=[]), str(ADAPTOR), 'exec'), globals())


def mul(a, b):
    out = set()
    for x in a:
        for y in b:
            z = tuple(u + v for u, v in zip(x, y))
            if all(u <= v for u, v in zip(z, (5, 4, 6))):
                if z in out:
                    out.remove(z)
                else:
                    out.add(z)
    return out


class Thom:
    def __init__(self, pair):
        self.name = 'M1 CP4 stable over-model ' + ('candidate actual pair' if pair else 'fixed representative')
        self.basis = sorted([(i, j, k) for i in range(6) for j in range(5)
                             for k in range(7 if pair else 1) if i+j+k <= TOP//2],
                            key=lambda z: (sum(z), z))
        self.index = {v: i for i, v in enumerate(self.basis)}
        self.degrees = [2*sum(z) for z in self.basis]
        self.twist = mul({(0,0,0), (0,0,2), (2,0,2), (4,0,0)},
                         {(0,0,0), (0,4,0), (0,0,1), (0,1,1), (0,2,1), (0,3,1)})
        if not pair:
            self.twist = {z for z in self.twist if z[2] == 0}

    def apply(self, n, value):
        if n % 2:
            return 0
        out = 0
        for index in core.bits(value):
            exponents = self.basis[index]
            for w in self.twist:
                left = n//2 - sum(w)
                if left < 0:
                    continue
                for a in range(left+1):
                    for b in range(left-a+1):
                        ds = (a, b, left-a-b)
                        if all(d <= e and comb(e,d) % 2 for e,d in zip(exponents,ds)):
                            target = tuple(e+d+t for e,d,t in zip(exponents,ds,w))
                            if target in self.index:
                                out ^= 1 << self.index[target]
        return out


def primary_relations(raw, module, resolution):
    P0, P1 = resolution[:2]
    gens = [j for j, (d, _) in enumerate(P1.gens) if d == 12]
    results = {}
    for name, alpha in [('x2', (2,0)), ('xy', (1,1)), ('y2', (0,2))]:
        terms = []
        relation = 0
        for a in range(6):
            for b in range(5):
                da, db = 5-alpha[0]-a, 4-alpha[1]-b
                if not (0 <= da <= a and 0 <= db <= b):
                    continue
                if not (comb(a,da)*comb(b,db)) % 2:
                    continue
                k = 2*(da+db)
                operation = 8-k
                if operation <= 0:
                    continue
                dual = (5-a, 4-b, 0)
                assert 2*sum(dual)+operation == 12
                value = 1 << module.index[raw.index[dual]]
                relation ^= P0.act(P0.lift(12-operation,value), core.AI[(operation,0,0,0)])
                terms.append({'Sq':operation,'monomial':dual})
        assert P0.apply(relation) == 0, (name, terms)
        witness = P1.lift(12,relation)
        row = sum(int(bool(witness & (1 << P1.index[(j,0)]))) << i
                  for i,j in enumerate(gens))
        results[name] = {'terms':terms,'first_row_mask':row,
                         'first_row':[int(bool(row & (1 << i))) for i in range(len(gens))]}
    return results


def report_module(raw, module, res):
    hzero = core.h0_products(res, 12)
    profile = {f'{s},{t}':sum(d == t for d,_ in P.gens)
               for s,P in enumerate(res) for t in range(TMAX+1) if 9 <= t-s <= 12}
    generators = []
    for s,P in enumerate(res):
        for j,(d, _) in enumerate(P.gens):
            if d-s != 11 or s == 0:
                continue
            previous = res[s-1]
            generators.append({'s':s,'t':d,'index':j,
                               'differential':[[previous.names[k][0],list(core.MON[previous.names[k][1]])]
                                               for k in core.bits(P.gens[j][1])]})
    return {'module_dimension':module.dim,'twist':sorted(raw.twist),
            'P0':[{'index':j,'degree':d,'support':[raw.basis[module.keep[k]] for k in core.bits(v)]}
                  for j,(d,v) in enumerate(res[0].gens)],
            'Ext':profile,'stem11_generators':generators,
            'h0':{k:v for k,v in hzero.items() if 9 <= int(k.split(',')[1])-int(k.split(',')[0]) <= 12},
            'conditional_primary_functionals':primary_relations(raw,module,res)}


started = time.monotonic()
rawB, rawA = Thom(True), Thom(False)
B, A = AdaptedModule(rawB,TOP), AdaptedModule(rawA,TOP)
RB = core.resolution(B,SMAX,TMAX,'M1 CP4 candidate stable over-model')
RA = core.resolution(A,SMAX,TMAX,'M1 CP4 fixed representative')
columns = [(1 << A.index[rawA.index[rawB.basis[j]]]
            if rawB.basis[j] in rawA.index else 0) for j in B.keep]
verify_map(B,A,columns)
comparison = core.comparison(RB,RA,columns)
report = {'scope':__doc__,'smax':SMAX,'tmax':TMAX,'skeleton':TOP,
          'Y':'CP5_x times CP4_y','pair_auxiliary':'CP6_t',
          'candidate_pair_twist':'(1+t^2+x^2*t^2+x^4)(1+y+t)(1+y)^3',
          'convention':'right modules over A^op equivalent to left Steenrod modules',
          'B':report_module(rawB,B,RB),'A':report_module(rawA,A,RA),
          'fixed_path_to_pair':map_profile(RB,RA,comparison,SMAX,TMAX),
          'dependencies':[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                          for p in (CORE,ADAPTOR,Path(__file__))],
          'elapsed_seconds':time.monotonic()-started}
out = ROOT/'build/auxiliary/M1_CP4_STABLE_OVERMODEL_PRIMARY_FRONTIER.json'
out.parent.mkdir(parents=True,exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
summary = {'output':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
           'elapsed_seconds':report['elapsed_seconds']}
for name in ('B','A'):
    summary[name] = {'dimension':report[name]['module_dimension'],
                     'stem11':{k:v for k,v in report[name]['Ext'].items()
                              if int(k.split(',')[1])-int(k.split(',')[0]) == 11},
                     'primary':report[name]['conditional_primary_functionals']}
summary['fixed_path_first_map'] = report['fixed_path_to_pair'].get('1,12')
print(json.dumps(summary,indent=2))
