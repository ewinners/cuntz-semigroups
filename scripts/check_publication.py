#!/usr/bin/env python3
"""Check publication inputs, links, source/PDF bindings and optional PDF destinations."""
from pathlib import Path
import argparse,collections,hashlib,json,posixpath,re,sys,urllib.parse
from publication_common import input_hashes, input_fingerprint, local_target as resolve_local_target, tex_links, without_comments, PublicationInputError
from publication_metadata import read_metadata, pdf_author_error, PublicationMetadataError
from check_bibliography import check as check_bibliography
ROOT=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--pdfs',action='store_true',help='Also inspect all PDFs using PyMuPDF.')
ap.add_argument('--output',default='build/publication-check.json')
args=ap.parse_args();errors=[];warnings=[];counts=collections.Counter()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def fail(kind,path,detail):errors.append({'kind':kind,'file':str(path),'detail':detail})
def deTeX(s):return s.replace(r'\#','#').replace(r'\_','_').replace(r'\%','%').replace(r'\&','&').replace(r'\allowbreak{}','')
def texlinks(t):
 return tex_links(t)
def private_locator(t):
 normalized=t.replace(r'\allowbreak{}','').replace(r'\_','_')
 return re.search(r'chatgpt\.com/(?:space|library)|(?:/Users/|/workspace/|/mnt/data/|/dev/shm/)|libfile_[0-9a-f]|page_[0-9a-f]{16}|(?:gp_recovery|gp_research|gp_pass_[0-9]+|pass_[0-9]+|prior_history|current_session|this_pass|history_audit)/|agents/|ADMINREF[0-9]*',normalized)
def local_target(source,url):
 try:return resolve_local_target(ROOT,source,url)
 except PublicationInputError as exc:
  fail('out-of-checkout-link',source,str(exc));return None,None

bibliography_report=check_bibliography(ROOT)
for problem in bibliography_report['problems']:
 fail('bibliography-'+problem['kind'],problem.get('source','catalog/bibliography.json'),problem['detail'])
counts.update(bibliography_documents=bibliography_report['documents'],bibliographic_works=bibliography_report['works'],bibliography_entries=bibliography_report['bibliography_entries'])

metadata={'status':'pending','pdf_author':''}
try:metadata=read_metadata(ROOT)
except PublicationMetadataError as exc:fail('publication-metadata','catalog/publication-metadata.json',str(exc))
texts={};standalone={};labels={};targets=collections.defaultdict(set)
for folder in ['manuscripts','supplements','notes','tex']:
 for p in (ROOT/folder).rglob('*.tex'):
  rel=str(p.relative_to(ROOT));t=without_comments(p.read_text());texts[rel]=t
  labs=re.findall(r'\\label\{([^}]+)\}',t);labels[rel]=set(labs)
  for lab,n in collections.Counter(labs).items():
   if n>1:fail('duplicate-label',rel,lab)
  if re.search(r'^\s*\\documentclass',t,re.M):standalone[rel]=p
  if rel in standalone:
   try:
    declared=input_hashes(ROOT,p)
    if metadata.get('status')=='approved-curatorial-attribution':
     if metadata['source'] not in declared:fail('missing-approved-attribution',rel,'The approved common attribution input is not included.')
     if t.count('\\ProjectMethodology')!=1:fail('missing-methodology-disclosure',rel,'Include the approved methodology once in the document.')
     if re.search(r'\bpdfauthor\s*=\s*\{\s*\}',t):fail('stale-PDF-author-override',rel,'An empty author override remains after attribution approval.')
   except PublicationInputError as exc:fail('missing-TeX-input',rel,str(exc))
  if private_locator(t):
   fail('private-locator',rel,'A private source or machine locator remains.')
  if re.search(r'\\_(?:\\allowbreak\{\})?\\(?:href|hyperref)\b',t):
   fail('malformed-math-link',rel,'An escaped subscript immediately before a link may indicate lost mathematical text.')

  if re.search(r'\\url\{https?://[^}]*\\textasciitilde\}',t):
   fail('split-URL',rel,'A username tilde is incorrectly outside its URL argument.')
  for url in texlinks(t):
   target,frag=local_target(rel,url)
   if target:
    counts['local_links']+=1
    if not (ROOT/target).is_file():fail('missing-link',rel,deTeX(url))
    if frag.startswith('nameddest='):targets[target].add(frag[len('nameddest='):])
# Local label references, including explicitly included LaTeX.
for rel,p in standalone.items():
 t=texts[rel];labs=set(labels[rel])
 try:declared=input_hashes(ROOT,p)
 except PublicationInputError:declared={rel:None}
 for dep in declared:
  child=ROOT/dep
  if dep!=rel and child.suffix=='.tex':
   labs.update(labels.get(dep,set()));t+='\n'+texts.get(dep,child.read_text())
 refs=set(re.findall(r'\\(?:ref\*?|eqref|pageref\*?|autoref)\{([^}]+)\}',t)+re.findall(r'\\hyperref\[([^]]+)\]',t))
 for lab in refs-labs:
  if '#' not in lab:fail('undefined-label',rel,lab)
 keys=set(re.findall(r'\\bibitem(?:\[[^]]*\])?\{([^}]+)\}',t))
 keys.update(re.findall(r'\\bibcite\{([^}]+)\}',t))
 if re.search(r'\\(?:re)?newcommand\{\\cite\}.*?\\hyperref\[ref:#2\]',t):keys.update(x[4:] for x in labs if x.startswith('ref:'))
 for refs in re.findall(r'\\cite\w*\*?(?:\[[^]]*\]){0,2}\{([^}]+)\}',t):
  for k in refs.split(','):
   if k.strip() not in keys:fail('undefined-citation',rel,k.strip())
# Markdown link files are checked independently of LaTeX compilation.
for p in ROOT.rglob('*.md'):
 if any(x in p.parts for x in ['.git','build']):continue
 rel=str(p.relative_to(ROOT));t=p.read_text()
 if private_locator(t):
  fail('private-locator',rel,'A private source or machine locator remains.')
 for url in re.findall(r'\]\(([^)\s]+)(?:\s+"[^"]*")?\)',t):
  target,frag=local_target(rel,url)
  if target:
   counts['local_links']+=1
   if not (ROOT/target).is_file():fail('missing-link',rel,url)
   if frag.startswith('nameddest='):targets[target].add(frag[len('nameddest='):])
# Build records bind all declared source inputs and the delivered PDF.
record_path=ROOT/'catalog/build.json'
records=json.loads(record_path.read_text()) if record_path.is_file() else []
by_source={x['source']:x for x in records}
if len(by_source)!=len(records):fail('duplicate-build-record','catalog/build.json','A source has multiple records.')
for rel in by_source.keys()-standalone.keys():fail('orphan-build-record','catalog/build.json',rel)
publications=json.loads((ROOT/'catalog/publications.json').read_text())
publication_sources=[x['source'] for x in publications]
if len(set(publication_sources))!=len(publication_sources):fail('duplicate-publication','catalog/publications.json','A source has multiple publication entries.')
if set(publication_sources)!=set(standalone):
 fail('publication-coverage','catalog/publications.json',{'missing':sorted(set(standalone)-set(publication_sources)),'extra':sorted(set(publication_sources)-set(standalone))})
for entry in publications:
 expected=str(Path(entry['source']).with_suffix('.pdf'))
 if entry.get('pdf')!=expected:fail('publication-PDF-path','catalog/publications.json',entry['source'])
for rel,p in standalone.items():
 r=by_source.get(rel)
 if not r:fail('missing-build-record',rel,'No compiled-source record.');continue
 if not r.get('success'):fail('failed-build',rel,r.get('error_tail','Compilation checks failed.'))
 if r.get('source_sha256')!=sha(p):fail('stale-source-binding',rel,'Top-level source differs from the compiled version.')
 try:
  actual_inputs=input_hashes(ROOT,p)
  if r.get('inputs')!=actual_inputs:fail('stale-input-binding',rel,'Recorded inputs differ from the complete recursive dependency set or its current digests.')
  if r.get('input_fingerprint')!=input_fingerprint(ROOT,p):fail('stale-input-fingerprint',rel,'Recursive input fingerprint mismatch.')
 except PublicationInputError as exc:fail('invalid-build-input',rel,str(exc))
 pdf=p.with_suffix('.pdf')
 if not pdf.is_file():fail('missing-PDF',rel,str(pdf.relative_to(ROOT)))
 elif sha(pdf)!=r.get('pdf_sha256'):fail('stale-PDF-binding',rel,'PDF digest differs from build record.')
 if r.get('largest_overfull_pt',0)>10:warnings.append({'kind':'overfull-box','file':rel,'points':r['largest_overfull_pt']})
results=json.loads((ROOT/'catalog/results.json').read_text())
if len({x['result'] for x in results})!=len(results):fail('duplicate-result-id','catalog/results.json','Result slugs are not unique.')
for r in results:
 for key in ['source','proof']:
  target,_,frag=r[key].partition('#')
  if not (ROOT/target).is_file():fail('missing-result-destination','catalog/results.json',r['result']+' -> '+r[key])
  if key=='proof' and frag.startswith('nameddest='):targets[target].add(frag[len('nameddest='):])
 for field in ['title','source','proof']:
  if re.search(r'page_[0-9a-f]{16}|libfile_|/Users/|/workspace/',str(r.get(field,''))):fail('private-result-field','catalog/results.json',r['result'])
for pdf,names in targets.items():
 tex=str(Path(pdf).with_suffix('.tex'))
 if tex in texts:
  dt=texts[tex]
  try:declared=input_hashes(ROOT,ROOT/tex)
  except PublicationInputError:declared={tex:None}
  for dep in declared:
   if dep!=tex and Path(dep).suffix=='.tex':dt+='\n'+texts.get(dep,(ROOT/dep).read_text())
  dests=set(re.findall(r'\\hypertarget\{([^}]+)\}',dt))
  for n in names-dests:fail('missing-source-destination',tex,n)
# Missing finite inputs must remain visibly conditional at their statement.
dependencies=json.loads((ROOT/'verification/dependencies.json').read_text())
result_map={r['result']:r for r in results};conditional=set()
for dep in dependencies:
 key=dep['result']
 if key not in result_map:
  fail('unknown-dependency-result','verification/dependencies.json',key);continue
 if not dep.get('availability','').startswith('unavailable'):continue
 conditional.add(key)
for key in sorted(conditional):
 row=result_map[key]
 if 'conditional' not in row.get('scope','').lower() or 'deferred' not in row.get('scope','').lower():
  fail('unqualified-missing-input','catalog/results.json',key)
 source=texts.get(row['source'],'');dest=row['proof'].partition('#nameddest=')[2]
 start=source.find('\\hypertarget{'+dest+'}') if dest else -1
 if start<0 or 'Conditional finite input' not in source[start:start+2200]:
  fail('missing-conditional-notice',row['source'],key)
counts.update(dependency_records=len(dependencies),conditional_results=len(conditional))
inputs=json.loads((ROOT/'verification/inputs.json').read_text())

input_map={row['file']:row for row in inputs}
for dep in dependencies:
 files=dep.get('files',[])
 if not files:continue
 names=set();known_digests=set()
 for filename in files:
  if filename not in input_map:
   fail('uncataloged-dependency-input','verification/dependencies.json',filename);continue
  row=input_map[filename]
  names.add(Path(filename).name)
  if row.get('original_filename'):names.add(Path(row['original_filename']).name)
  known_digests.update(row.get(key) for key in ('sha256','original_sha256','original_digest') if row.get(key))
 replacement=dep.get('replacement_verifier')
 if replacement:
  if not (ROOT/replacement).is_file():
   fail('missing-replacement-verifier','verification/dependencies.json',replacement)
 elif Path(dep.get('input_name','')).name not in names:
  fail('dependency-input-identity','verification/dependencies.json',dep.get('input_name','')+' does not identify a supplied payload or documented alias.')
 if dep.get('expected_digest') and dep['expected_digest'] not in known_digests:
  fail('dependency-expected-digest','verification/dependencies.json',dep.get('input_name','')+' does not match its recorded supplied or original digest.')

for item in inputs:
 p=ROOT/item['file']
 if not p.is_file() or sha(p)!=item['sha256']:fail('input-digest',item['file'],'Payload absent or changed.')
 if p.is_file() and p.suffix in {'.py','.js','.cpp','.json','.md','.txt','.csv'}:
  if private_locator(p.read_text(errors='replace')):
   fail('private-input-locator',item['file'],'Auxiliary input contains a private source or machine locator.')
for line in (ROOT/'verification/certificate-inputs.sha256').read_text().splitlines():
 digest,name=line.split('  ',1)
 if not (ROOT/name).is_file() or sha(ROOT/name)!=digest:fail('essential-input-digest',name,'Exact certificate input changed.')
counts.update(documents=len(standalone),results=len(results),verification_inputs=len(inputs),explicit_PDF_destinations=sum(len(v) for v in targets.values()))
pdf_report=[]
if args.pdfs:
 try:import fitz
 except ImportError:raise SystemExit('Install PyMuPDF 1.26.5 to use --pdfs.')
 for rel,p in sorted(standalone.items()):
  pdf=p.with_suffix('.pdf');pr=str(pdf.relative_to(ROOT))
  if not pdf.exists():continue
  try:
   d=fitz.open(pdf);names=d.resolve_names()
   if len(d)==0:fail('empty-PDF',pr,'No pages.')
   author_error=pdf_author_error(d.metadata.get('author',''),metadata)
   if author_error:fail(author_error,pr,{'expected':metadata.get('pdf_author',''),'actual':d.metadata.get('author','')})
   for target in targets.get(pr,set()):
    if target not in names:fail('missing-PDF-destination',pr,target)
   pdf_report.append({'pdf':pr,'pages':len(d),'named_destinations':len(names)})
   counts['PDF_pages']+=len(d)
   d.close()
  except Exception as exc:fail('PDF-parse',pr,str(exc))
report={'success':not errors,'scope':'Publication integrity and reproducibility only; not a proof of the complete mathematical collection.','counts':dict(counts),'errors':errors,'warnings':warnings,'pdfs':pdf_report}
out=ROOT/args.output;out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'success':not errors,'counts':dict(counts),'errors':len(errors),'warnings':len(warnings),'report':str(out.relative_to(ROOT))},indent=2))
if errors:
 for e in errors[:15]:print(json.dumps(e,ensure_ascii=False))
 raise SystemExit(1)
