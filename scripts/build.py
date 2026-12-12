#!/usr/bin/env python3
"""Compile the editable publication sources; Python 3 standard library only."""
from pathlib import Path
import argparse,concurrent.futures,hashlib,json,os,re,shutil,subprocess,sys
from publication_common import input_hashes, input_fingerprint, PublicationInputError
ROOT=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--only',action='append',default=[],help='Build paths containing this substring; repeatable.')
ap.add_argument('--jobs',type=int,default=4)
ap.add_argument('--changed',action='store_true',help='Build only missing, failed, or source/PDF-hash-stale receipt entries.')
ap.add_argument('--engine',choices=['auto','pdflatex','xelatex','tectonic'],default='auto')
args=ap.parse_args()
sources=[]
for folder in ['manuscripts','supplements','notes']:
 for p in (ROOT/folder).rglob('*.tex'):
  if not re.search(r'^\s*\\documentclass',p.read_text(errors='replace'),re.M):continue
  if args.only and not any(x in str(p.relative_to(ROOT)) for x in args.only):continue
  sources.append(p)
sources=sorted(set(sources))
def inputs(p,seen=None):
 return input_hashes(ROOT,p)
def fingerprint(p):
 return input_fingerprint(ROOT,p)

receipt=ROOT/'catalog/build.json'
old=json.loads(receipt.read_text()) if receipt.exists() else []
previous={r['source']:r for r in old}
if args.changed:
 def needs_build(p):
  r=previous.get(str(p.relative_to(ROOT)),{});pdf=p.with_suffix('.pdf')
  return not (r.get('success') and r.get('input_fingerprint')==fingerprint(p) and pdf.is_file() and r.get('pdf_sha256')==hashlib.sha256(pdf.read_bytes()).hexdigest())
 sources=[p for p in sources if needs_build(p)]
if not sources:
 print('No matching sources require a build.');raise SystemExit(0)
(ROOT/'build/logs').mkdir(parents=True,exist_ok=True)
def auxiliary_state(p):
 # A table of contents can change without a LaTeX rerun warning.
 # Require a fixed point for the files that carry cross-pass navigation.
 return {suffix:hashlib.sha256(p.with_suffix(suffix).read_bytes()).hexdigest()
         for suffix in ('.aux','.toc','.out','.lof','.lot','.nav','.snm')
         if p.with_suffix(suffix).is_file()}

def compile_one(p):
 rel=str(p.relative_to(ROOT));s=p.read_text()
 engine=args.engine if args.engine!='auto' else ('xelatex' if 'fontspec' in s or '\\setmainfont' in s else 'pdflatex')
 try:
  r={'source':rel,'engine':engine,'source_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'inputs':inputs(p),'input_fingerprint':fingerprint(p)}
 except PublicationInputError as exc:
  return {'source':rel,'success':False,'error':str(exc)}
 if not shutil.which(engine):return {**r,'success':False,'error':f'{engine} is not installed'}
 output='';code=0
 passes=1 if engine=='tectonic' else 4
 rerun=False;completed=0;auxiliary_stable=False
 for i in range(passes):
  before_auxiliary=auxiliary_state(p)
  command=[engine,'-X','compile','--keep-logs',p.name] if engine=='tectonic' else [engine,'-interaction=nonstopmode','-halt-on-error','-file-line-error',p.name]
  cp=subprocess.run(command,cwd=p.parent,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
  output=cp.stdout;code=cp.returncode
  completed=i+1
  (ROOT/'build/logs'/(rel.replace('/','__')+f'.pass{i+1}.log')).write_text(output)
  if code:break
  rerun=bool(re.search(r'Label\(s\) may have changed|Rerun to get cross-references right|Please \(re\)run',output))
  auxiliary_stable=engine=='tectonic' or auxiliary_state(p)==before_auxiliary
  if engine!='tectonic' and i>=1 and not rerun and auxiliary_stable:break
 log=p.with_suffix('.log').read_text(errors='replace') if p.with_suffix('.log').exists() else output
 missing=sorted(set(re.findall(r'Missing character: There is no (.*?) in font',log)+re.findall(r'could not represent character "([^"]+)"',output)))
 undefined=bool(re.search(r'There were undefined (?:references|citations)|Citation .+ undefined|Reference .+ undefined',log))
 over=[float(x) for x in re.findall(r'Overfull \\hbox \(([\d.]+)pt too wide\)',log)]
 pdf=p.with_suffix('.pdf')
 data=pdf.read_bytes() if pdf.exists() else b''
 valid_pdf=len(data)>1024 and data.startswith(b'%PDF-') and b'%%EOF' in data[-2048:]
 r.update(success=code==0 and valid_pdf and not missing and not undefined and not rerun and auxiliary_stable,exit_code=code,passes=completed,valid_pdf_envelope=valid_pdf,stable_references=not rerun and auxiliary_stable,stable_auxiliary_files=auxiliary_stable,missing_glyphs=missing,undefined_references=undefined,overfull_boxes=len(over),largest_overfull_pt=max(over,default=0))
 if code:r['error_tail']=output[-2000:]
 if pdf.exists():r.update(pdf=str(pdf.relative_to(ROOT)),pdf_bytes=pdf.stat().st_size,pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest())
 return r
results=[]
combined={x['source']:x for x in old}
def save_receipt():
 temp=ROOT/'build'/'build-verification.tmp'
 temp.write_text(json.dumps(list(combined.values()),indent=2,ensure_ascii=False)+'\n')
 os.replace(temp,receipt)
with concurrent.futures.ThreadPoolExecutor(max_workers=max(1,args.jobs)) as ex:
 for r in ex.map(compile_one,sources):
  results.append(r);combined[r['source']]=r;save_receipt();print(json.dumps(r,ensure_ascii=False),flush=True)
save_receipt()
sys.exit(0 if all(r['success'] for r in results) else 1)
