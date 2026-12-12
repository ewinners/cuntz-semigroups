#!/usr/bin/env python3
"""New higher-filtration Ext frontier for the fourteen-skeleton of the pair spectrum.

The first two rows are inherited, and are not counted as new results. This extends
the finite resolution through filtration eight to expose higher-filtration and
h-zero cokernel gates. It never asserts permanence or an actual group structure.
The fourteen-skeleton has the same pi-thirteen as the whole connective even-cell
Thom spectrum. Every original file is read-only.
"""
from pathlib import Path
import ast, hashlib, importlib.util, json, sys, time
from math import comb

ROOT = Path(__file__).resolve().parents[2]
OLD = Path(__file__).resolve().parent
CORE = OLD / 'c7_a2_minimal_resolution.py'
spec = importlib.util.spec_from_file_location('cp7_higher_frontier_core', CORE)
core = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = core
spec.loader.exec_module(core)
TMAX = 22
SMAX = 9
started = time.monotonic()
core.configure_algebra('full', TMAX)

def definitions(path, names):
    tree = ast.parse(path.read_text())
    nodes = [n for n in tree.body if isinstance(n, (ast.ClassDef, ast.FunctionDef)) and n.name in names]
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), 'exec'), globals())

definitions(OLD / 'm3_absolute_adams_e2.py', {'AdaptedModule'})
definitions(OLD / 'exploratory_cp7_transfer_model_first_invariants.py', {'mul', 'ThreeVariableThom'})
one = {(0, 0, 0)}
linear = one | {(0, 1, 0), (0, 0, 1)}
twist = mul({(0, 0, 0), (0, 0, 2), (2, 0, 2), (4, 0, 0)}, mul(mul(linear, linear), linear))
thom = ThreeVariableThom()
thom.name = 'Fourteen-skeleton of the accepted CP7 pair spectrum'
module = AdaptedModule(thom, 14)
resolution = core.resolution(module, SMAX, TMAX, 'CP7 new higher-filtration frontier')
hzero = core.h0_products(resolution, 14)
report = {
    'scope': __doc__, 'smax': SMAX, 'tmax': TMAX, 'module_top_cell': 14,
    'module_dimension': module.dim, 'algebra_dimension': core.NA,
    'Ext_near_stem13': {}, 'h0_near_stem13': {},
    'stem13_generators': [],
    'dependencies': [
        {'path': str(p.relative_to(ROOT)), 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
        for p in (CORE, OLD / 'm3_absolute_adams_e2.py', OLD / 'exploratory_cp7_transfer_model_first_invariants.py')
    ],
}
for s, P in enumerate(resolution):
    for t in range(TMAX + 1):
        if not 11 <= t - s <= 14:
            continue
        gens = [j for j, (d, _) in enumerate(P.gens) if d == t]
        report['Ext_near_stem13'][f'{s},{t}'] = len(gens)
        if f'{s},{t}' in hzero:
            report['h0_near_stem13'][f'{s},{t}'] = hzero[f'{s},{t}']
        if t - s == 13 and s:
            previous = resolution[s - 1]
            for j in gens:
                report['stem13_generators'].append({
                    'filtration': s, 'internal_degree': t, 'index': j,
                    'differential': [
                        [previous.names[k][0], list(core.MON[previous.names[k][1]])]
                        for k in core.bits(P.gens[j][1])
                    ],
                })
assert report['Ext_near_stem13']['1,14'] == 4
assert report['Ext_near_stem13']['2,15'] == 4
report['elapsed_seconds'] = time.monotonic() - started
out = ROOT / 'build/auxiliary/CP7_HIGHER_FILTRATION_EXT_FRONTIER.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps({'output': str(out), 'sha256': hashlib.sha256(out.read_bytes()).hexdigest(),
 'stem13': {k:v for k,v in report['Ext_near_stem13'].items() if int(k.split(',')[1])-int(k.split(',')[0])==13},
 'h0_stem13': {k:{a:b for a,b in v.items() if a!='rows'} for k,v in report['h0_near_stem13'].items() if int(k.split(',')[1])-int(k.split(',')[0])==13},
 'elapsed_seconds': report['elapsed_seconds']}, indent=2))
