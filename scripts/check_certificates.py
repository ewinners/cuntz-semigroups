#!/usr/bin/env python3
"""Reproduce the retained finite certificates from their exact source inputs."""
from pathlib import Path
import argparse,hashlib,json,shutil,subprocess,sys,tempfile,time
ROOT=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--full',action='store_true',help='Also evaluate the entire finite physical boundary and the independent coefficient-rank, Baer and CP7 endpoint certificates.')
ap.add_argument('--output',default='build/verification',help='Directory for fresh logs and receipts.')
args=ap.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=True)
manifest=ROOT/'verification/certificate-inputs.sha256'
bindings=[]
for line in manifest.read_text().splitlines():
 digest,name=line.split('  ',1);p=ROOT/name
 if hashlib.sha256(p.read_bytes()).hexdigest()!=digest:raise SystemExit('Input mismatch: '+name)
 bindings.append({'path':name,'sha256':digest})
node=shutil.which('node')
if not node:raise SystemExit('Node.js is required.')
runs=[]
with tempfile.TemporaryDirectory(prefix='cuntz-certificates-') as td:
 work=Path(td);physical=work/'physical';shutil.copytree(ROOT/'verification/stage5/physical',physical)
 unitary=work/'unitary';unitary.mkdir()
 for name in ['verify_c5_a2_certificates.py','c5_a2_certificates.json']:
  shutil.copyfile(ROOT/'verification/unitary-inclusion'/name,unitary/name)
 commands=[
  ('physical-full' if args.full else 'physical-inputs',[node,'--max-old-space-size=2048',str(physical/'portable_verifier/verify_complete_physical_certificate.js'),str(physical)]+([] if args.full else ['--check-inputs']),physical),
  ('symbolic-bar',[sys.executable,str(physical/'portable_verifier/independent_symbolic_bar_audit.py')],physical/'portable_verifier'),
  ('actual-adem-lift',[sys.executable,str(physical/'portable_verifier/independent_halved_lift_audit.py')],physical/'portable_verifier'),
  ('degree-33-c5',[sys.executable,str(unitary/'verify_c5_a2_certificates.py')],unitary)]
 if args.full:
  commands.extend([
   ('independent-coefficient-ranks',[sys.executable,str(ROOT/'scripts/check_old81_coefficient_ranks.py'),'--output',str(out/'old81-coefficient-ranks.json')],ROOT),
   ('independent-baer-extension',[sys.executable,str(ROOT/'scripts/check_baer_extension.py'),'--output',str(out/'baer-extension-independent.json')],ROOT),
   ('cp7-endpoint',[sys.executable,str(ROOT/'scripts/check_cp7_endpoint.py'),'--output',str(out/'cp7-endpoint.json')],ROOT)])
 for name,argv,cwd in commands:
  start=time.time();print(json.dumps({'started':name}),flush=True)
  with (out/(name+'.log')).open('w') as log:
   c=subprocess.run(argv,cwd=cwd,stdout=log,stderr=subprocess.STDOUT)
  record={'name':name,'returncode':c.returncode,'seconds':time.time()-start,'log':name+'.log'}
  runs.append(record);print(json.dumps(record),flush=True)
  if c.returncode:raise SystemExit(c.returncode)
 for base in [physical,physical/'portable_verifier',unitary]:
  for f in base.glob('*.json'):
   if f.name in ['PORTABLE_INPUT_BINDING_RECEIPT.json','PORTABLE_COMPLETE_PHYSICAL_REPLAY.json','PORTABLE_FINAL_RESIDUAL.json','INDEPENDENT_SYMBOLIC_BAR_AUDIT_RECEIPT.json','INDEPENDENT_HALVED_LIFT_AUDIT_RECEIPT.json','verification-receipt.json']:
    shutil.copyfile(f,out/f.name)
receipt={'scope':'Exact finite computations only; geometric and operator-algebra reductions require their mathematical proofs.','full_physical_boundary_replayed':args.full,'independent_reconstructions_replayed':args.full,'input_bindings':bindings,'runs':runs,'all_commands_succeeded':all(r['returncode']==0 for r in runs)}
(out/'verification.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps({'verified':True,'full':args.full,'checks':len(runs),'output':str(out)}))
