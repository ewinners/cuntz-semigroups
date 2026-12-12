#!/usr/bin/env python3
"""Exact bounded M2 parity relator; geometric ABK identification is separate."""
from pathlib import Path
import contextlib, hashlib, io, json

ROOT = Path(__file__).resolve().parents[2]
driver=Path(__file__).with_name('m2_cp5_pair_adams_frontier.py')
ns = {'__file__':str(driver), '__name__':'m2_parity_definitions'}
exec(driver.read_text().split('started = time.monotonic()')[0], ns)
core = ns['core']
terms = [(12,(0,0,0)),(8,(2,0,0)),(8,(0,2,0)),(4,(2,2,0))]
report = {'scope':__doc__, 'relator':'Sq12 U + Sq8((x^2+y^2)U) + Sq4(x^2*y^2 U)',
          'terms':terms, 'modules':{}}
for name,pair in [('B',True),('A',False)]:
    raw=ns['Thom'](pair)
    module=ns['AdaptedModule'](raw,12)
    with contextlib.redirect_stdout(io.StringIO()):
        res=core.resolution(module,2,14,'M2 parity relator')
    P0,P1=res[:2]
    relation=0
    for sq,monomial in terms:
        value=1 << module.index[raw.index[monomial]]
        relation ^= P0.act(P0.lift(12-sq,value),core.AI[(sq,0,0,0)])
    assert P0.apply(relation)==0
    witness=P1.lift(12,relation)
    generators=[j for j,(d,_) in enumerate(P1.gens) if d==12]
    row=[int(bool(witness & (1 << P1.index[(j,0)]))) for j in generators]
    primary=ns['primary_relations'](raw,module,res)
    expected=[a^b for a,b in zip(primary['x']['first_row'],primary['y']['first_row'])]
    assert row==expected
    report['modules'][name]={'first_generator_indices':generators,'parity_first_row':row,
                             'primary_x':primary['x']['first_row'],
                             'primary_y':primary['y']['first_row'],
                             'parity_equals_primary_sum':True,
                             'relation_image_zero':True}
report['dependencies']=[{'path':str(p.relative_to(ROOT)),
                         'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                        for p in (driver,Path(__file__),
                        Path(__file__).with_name('M2_CP5_PAIR_AND_FIXED_PATH_ADAMS_FRONTIER.json'))]
out=ROOT/'build/auxiliary/M2_CP5_CANDIDATE_ABK_PARITY_RELATOR.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                  'modules':report['modules']},indent=2))
