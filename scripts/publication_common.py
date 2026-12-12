"""Shared file and dependency checks for the publication build.

Only files inside the checkout may supply publication inputs. TeX dependency
paths are resolved from the compiling document's directory, as in the build.
"""
from pathlib import Path
import hashlib,json,posixpath,re,urllib.parse

class PublicationInputError(ValueError):
    pass

def without_comments(text):
    # Hyperref reads URL arguments with percent signs as literal URL bytes.
    # Preserve those arguments while removing actual TeX comments.
    spans=[]
    for match in re.finditer(r'\\(?:href|url|nolinkurl)\s*\{',text):
        try:_,end=brace_group(text,match.end()-1)
        except PublicationInputError:continue
        spans.append((match.start(),end))
    spans.extend((m.start(),m.end()) for m in re.finditer(
        r'\\begin\{(?:verbatim|Verbatim|lstlisting|minted)\}.*?\\end\{(?:verbatim|Verbatim|lstlisting|minted)\}',
        text,re.S))
    spans.sort();pieces=[];last=0;span_index=0
    for match in re.finditer(r'(?<!\\)%',text):
        index=match.start()
        if index<last:continue
        while span_index<len(spans) and spans[span_index][1]<=index:span_index+=1
        if span_index<len(spans) and spans[span_index][0]<=index<spans[span_index][1]:continue
        end=text.find('\n',index)
        if end<0:end=len(text)
        pieces.append(text[last:index]);last=end
    pieces.append(text[last:])
    return ''.join(pieces)

def inside(root,path):
    root=Path(root).resolve();path=Path(path).resolve()
    try:path.relative_to(root)
    except ValueError:
        raise PublicationInputError('Path leaves the checkout: '+str(path))
    return path

def brace_group(text,start):
    if start>=len(text) or text[start]!='{':return None,start
    depth=1;i=start+1
    while i<len(text):
        if text[i]=='{' and text[i-1]!='\\':depth+=1
        elif text[i]=='}' and text[i-1]!='\\':
            depth-=1
            if depth==0:return text[start+1:i],i+1
        i+=1
    raise PublicationInputError('Unclosed TeX argument.')

def input_hashes(root,source):
    root=Path(root).resolve();source=inside(root,source)
    compile_dir=source.parent;seen=set();out={}
    graphics_dirs=[compile_dir]
    def visit(p):
        p=inside(root,p)
        if p in seen:return
        if not p.is_file():
            raise PublicationInputError('Missing declared input: '+str(p.relative_to(root)))
        seen.add(p);out[str(p.relative_to(root))]=hashlib.sha256(p.read_bytes()).hexdigest()
        if p.suffix!='.tex':return
        text=without_comments(p.read_text())
        for m in re.finditer(r'\\graphicspath\s*\{',text):
            body,_=brace_group(text,m.end()-1)
            for name in re.findall(r'\{([^{}]+)\}',body):
                q=inside(root,compile_dir/name)
                if q not in graphics_dirs:graphics_dirs.append(q)
        for m in re.finditer(r'\\(input|include|includegraphics)\s*(?:\[[^\]]*\])?\s*\{',text):
            name,_=brace_group(text,m.end()-1)
            if re.search(r'#[1-9]|\\',name):
                raise PublicationInputError('Dynamic input requires an explicit supported declaration: '+name)
            if m[1]=='includegraphics':
                suffixes=[''] if Path(name).suffix else ['.pdf','.png','.jpg','.jpeg','.mps','.eps']
                candidates=[inside(root,d/(name+suffix)) for d in graphics_dirs for suffix in suffixes]
            else:
                candidates=[inside(root,compile_dir/(name if Path(name).suffix else name+'.tex'))]
            found=next((q for q in candidates if q.is_file()),None)
            if found is None:raise PublicationInputError('Missing declared input: '+name+' in '+str(p.relative_to(root)))
            visit(found)
    visit(source)
    return out

def input_fingerprint(root,source):
    return hashlib.sha256(json.dumps(input_hashes(root,source),sort_keys=True).encode()).hexdigest()

def local_target(root,source,url):
    url=url.replace(r'\#','#').replace(r'\_','_').replace(r'\%','%').replace(r'\&','&').replace(r'\allowbreak{}','')
    if re.match(r'^[a-z][a-z0-9+.-]*:',url,re.I) or url.startswith('//'):return None,None
    url=urllib.parse.unquote(url)
    base,_,frag=url.partition('#')
    if not base:return None,None
    target=posixpath.normpath(posixpath.join(posixpath.dirname(source),base))
    path=inside(root,Path(root)/target)
    return str(path.relative_to(Path(root).resolve())),frag

def tex_links(text):
    for m in re.finditer(r'\\(?:href|url)\s*\{',text):
        value,_=brace_group(text,m.end()-1)
        prefix=text[text.rfind('\n',0,m.start())+1:m.start()]
        # Only the body of an actual parameterized command definition may
        # contain a link template. A real link ending #123 is still checked.
        if re.search(r'#[1-9](?![0-9])',value) and re.search(r'\\(?:newcommand|renewcommand|providecommand|def)\b',prefix):
            continue
        yield value
    for m in re.finditer(r'\\(paper|notepaper)\{([^}]+)\}',text):
        yield ('../' if m[1]=='paper' else '../../notes/')+m[2]+'/main.pdf'
