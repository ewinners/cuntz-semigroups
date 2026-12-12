#!/usr/bin/env python3
"""Reproduce the specified small spectral-probe examples; this is not a general theorem check."""
from pathlib import Path
import argparse,hashlib,json,os,shlex,shutil,subprocess,sys,tempfile
ROOT=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output',default='build/spectral-probe-examples.json')
args=ap.parse_args()
expected_static={17:3,19:3,23:4,29:6,31:6}
expected_adaptive={17:(1,1),19:(2,1),23:(2,2),29:(3,2),31:(3,2),37:(3,3),41:(3,3),43:(4,3)}
def run(command):
 p=subprocess.run(command,cwd=ROOT,capture_output=True,text=True,check=True)
 return [json.loads(line) for line in p.stdout.splitlines() if line.startswith('{')]
compiler=os.environ.get('CXX','c++')
if not shutil.which(compiler):raise SystemExit('A C++17 compiler is required; set CXX and CXXFLAGS if necessary.')
src=ROOT/'verification/spectral-probes/probe_search.cpp'
py=ROOT/'verification/spectral-probes/adaptive_probe_search.py'
with tempfile.TemporaryDirectory(prefix='spectral-probes-') as tmp:
 binary=str(Path(tmp)/'probe-search')
 subprocess.run([compiler,'-std=c++17','-O2',*shlex.split(os.environ.get('CXXFLAGS','')),str(src),'-o',binary],check=True,capture_output=True,text=True)
 static=run([binary,'17','31'])
 adaptive=run([sys.executable,str(py),'17','43','--brute-through','43'])
 found={x['p']:x['k'] for x in static if x['event']=='optimal'}
 if found!=expected_static:raise SystemExit('Nonadaptive examples disagree: '+repr(found))
 found_adaptive={(x['prime'],bool(x['known_unlabeled'])):x['worst'] for x in adaptive}
 wanted={(p,bool(i)):v for p,values in expected_adaptive.items() for i,v in enumerate(values)}
 if found_adaptive!=wanted:raise SystemExit('Adaptive examples disagree: '+repr(found_adaptive))
 # Timing and search order are not mathematical results.
 for row in static:row.pop('elapsed_seconds',None)
 for row in adaptive:row.pop('seconds',None)
 report={'success':True,'scope':'Five nonadaptive optima at primes 17 through 31, and sixteen adaptive cases at primes 17 through 43 with the exhaustive recursive cross-check enabled. No larger range is claimed.',
 'inputs':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (src,py)},
 'static':static,'adaptive':adaptive}
 out=ROOT/args.output;out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(report,indent=2)+'\n')
 print(json.dumps({'success':True,'nonadaptive_primes':len(expected_static),'adaptive_cases':len(wanted),'report':str(out.relative_to(ROOT))}))
