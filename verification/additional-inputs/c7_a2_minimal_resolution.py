#!/usr/bin/env python3
"""Exploratory exact A(2) resolutions for the seven-field bottom map.

This computes graded minimal right-module resolutions over the finite dual
of the inherited opposite Milnor coalgebra.  It makes no automatic Adams
permanence or topological vanishing assertion.  All algebra, module,
resolution, and comparison-map identities are checked over F_2.
"""
from pathlib import Path
from itertools import product
from collections import defaultdict
import sys, json, hashlib, time, argparse

PRIOR = Path(__file__).resolve().parent
sys.path.insert(0, str(PRIOR))
from c5_cobar_probe import coproduct, coaction, degree, monomials

def configure_algebra(algebra,cutoff):
    global MON,AI,AD,NA,MUL
    if algebra=='a2':
        MON=sorted(((a,b,c,0) for a,b,c in product(range(8),range(4),range(2))),key=lambda a:(degree(a),a))
    else:
        assert cutoff<31, 'The inherited Milnor coordinates omit xi_5.'
        MON=sorted((a for d in range(cutoff+1) for a in monomials(d)),key=lambda a:(degree(a),a))
    AI={a:i for i,a in enumerate(MON)}
    AD=[degree(a) for a in MON]
    NA=len(MON)
    MUL=[[0]*NA for _ in range(NA)]
    for ci,c in enumerate(MON):
        for a,b in coproduct(c):
            if a in AI and b in AI:
                MUL[AI[a]][AI[b]] ^= 1 << ci

def bits(v):
    while v:
        p = (v & -v).bit_length()-1
        yield p
        v &= v-1

def xor_values(v, values):
    out=0
    for j in bits(v): out ^= values[j]
    return out

def red(v, piv):
    while v:
        p=v.bit_length()-1
        if p not in piv: break
        v ^= piv[p]
    return v

def add_span(v,piv):
    v=red(v,piv)
    if v:piv[v.bit_length()-1]=v
    return bool(v)

def multiply(a,b):
    out=0
    for j in bits(a):out ^= xor_values(b,MUL[j])
    return out

class FiniteModule:
    def __init__(self, bottom, top):
        self.bottom,self.top=bottom,top
        self.degrees=[2*j for j in range(top-bottom+1)]
        self.dim=len(self.degrees)
        self.action=[[0]*NA for _ in range(self.dim)]
        if bottom==top==0:
            self.action[0][0]=1
        else:
            for n in range(bottom,top+1):
                for k,a in coaction(n,bottom):
                    if a in AI:
                        self.action[k-bottom][AI[a]] ^= 1 << (n-bottom)
    def act(self,v,a):
        return xor_values(v,[row[a] for row in self.action])

class FreeModule:
    def __init__(self, gens, ambient, tmax):
        # A generator is (degree, image in the preceding module).
        self.gens=gens
        self.ambient=ambient
        self.tmax=tmax
        self.names=sorted(((g,a) for g,(d,v) in enumerate(gens) for a in range(NA)
                           if d+AD[a]<=tmax),key=lambda ga:(gens[ga[0]][0]+AD[ga[1]],ga))
        self.index={name:i for i,name in enumerate(self.names)}
        self.degrees=[gens[g][0]+AD[a] for g,a in self.names]
        self.dim=len(self.names)
        self.cols=[ambient.act(gens[g][1],a) for g,a in self.names]
        self.by_degree=defaultdict(list)
        for j,d in enumerate(self.degrees):self.by_degree[d].append(j)
        self._act={}
        self._solvers={}
    def act(self,v,a):
        out=0
        for j in bits(v):
            key=(j,a)
            z=self._act.get(key)
            if z is None:
                g,b=self.names[j]
                z=0
                for c in bits(MUL[b][a]):
                    name=(g,c)
                    if name in self.index:z ^= 1 << self.index[name]
                self._act[key]=z
            out ^= z
        return out
    def apply(self,v):return xor_values(v,self.cols)
    def solver(self,d):
        if d not in self._solvers:
            piv={}; kernels=[]
            for j in self.by_degree.get(d,[]):
                v=self.cols[j]; witness=1<<j
                while v:
                    p=v.bit_length()-1
                    if p not in piv:
                        piv[p]=(v,witness);break
                    a,b=piv[p];v^=a;witness^=b
                if not v:kernels.append(witness)
            self._solvers[d]=(piv,kernels)
        return self._solvers[d]
    def lift(self,d,target):
        piv,_=self.solver(d);w=0;v=target
        while v:
            p=v.bit_length()-1
            if p not in piv:raise AssertionError(('not in differential image',d,p))
            a,b=piv[p];v^=a;w^=b
        assert self.apply(w)==target
        return w
    def kernel_basis(self):
        return {d:self.solver(d)[1] for d in range(self.tmax+1)}

def minimal_cover(ambient, kernel_by_degree, tmax):
    spans=defaultdict(dict);gens=[]
    for d in range(tmax+1):
        for v in kernel_by_degree.get(d,[]):
            v=red(v,spans[d])
            if not v:continue
            assert all(ambient.degrees[j]==d for j in bits(v))
            gens.append((d,v))
            for a in range(NA):
                if d+AD[a]<=tmax:
                    add_span(ambient.act(v,a),spans[d+AD[a]])
    free=FreeModule(gens,ambient,tmax)
    for d in range(tmax+1):
        expected={}
        for v in kernel_by_degree.get(d,[]):add_span(v,expected)
        assert len(spans[d])==len(expected),('cover dimension',d)
        assert all(not red(v,expected) for v in spans[d].values())
    return free

def resolution(module,smax,tmax,label):
    K=defaultdict(list)
    for j,d in enumerate(module.degrees):
        if d<=tmax:K[d].append(1<<j)
    ambient=module;out=[]
    for s in range(smax+1):
        P=minimal_cover(ambient,K,tmax)
        if s:
            assert all(not ambient.apply(v) for d,v in P.gens)
            # Minimality: every differential into a free module has no
            # unit coefficient, so Hom_A(-,F_2) has zero differential.
            assert all(ambient.names[j][1]!=0 for d,v in P.gens for j in bits(v))
        out.append(P)
        profile=dict(sorted((d,sum(gd==d for gd,v in P.gens)) for d in set(gd for gd,v in P.gens)))
        print(label,'s',s,'generators',len(P.gens),'free dimension',P.dim,'profile',profile,flush=True)
        K=P.kernel_basis();ambient=P
    return out

def comparison(source, target, module_map):
    # Lift the degree-zero module map source[-1] -> target[-1].
    prev_cols=module_map;maps=[];gen_maps=[]
    for s,(PX,PS) in enumerate(zip(source,target)):
        lifts=[]
        for d,v in PX.gens:
            z=xor_values(v,prev_cols)
            lifts.append(PS.lift(d,z))
        cols=[PS.act(lifts[g],a) for g,a in PX.names]
        assert all(PS.apply(cols[j])==xor_values(PX.cols[j],prev_cols) for j in range(PX.dim))
        maps.append(cols);gen_maps.append(lifts);prev_cols=cols
    return gen_maps

def h0_products(resolution,maxstem):
    """Yoneda product with h0 from the length-two Sq^1 module extension.

    Lift a generator cochain to E=<e0,e1>, e0 Sq^1=e1.  Its coboundary
    reads exactly the Sq^1 coefficient in the next minimal differential.
    Rows are source Ext basis vectors and columns are target vectors.
    """
    out={}
    sq1=AI[(1,0,0,0)]
    for s in range(len(resolution)-1):
        P,Q=resolution[s],resolution[s+1]
        for t in sorted(set(d for d,v in P.gens)):
            if t-s>maxstem or t+1>Q.tmax:continue
            old=[j for j,(d,v) in enumerate(P.gens) if d==t]
            new=[j for j,(d,v) in enumerate(Q.gens) if d==t+1]
            rows=[]
            for j in old:
                pos=P.index.get((j,sq1))
                rows.append([int(pos is not None and bool(Q.gens[k][1]&(1<<pos))) for k in new])
            piv={}
            for row in rows:add_span(sum(v<<k for k,v in enumerate(row)),piv)
            out[f'{s},{t}']={'source_dimension':len(old),'target_dimension':len(new),
                            'rank':len(piv),'rows':rows}
    return out

def verify_algebra_and_module(module):
    assert all(MUL[0][a]==1<<a and MUL[a][0]==1<<a for a in range(NA))
    for a in range(NA):
        for b in range(NA):
            assert all(AD[c]==AD[a]+AD[b] for c in bits(MUL[a][b]))
    # Checking on an algebra generating set suffices for module identities;
    # the complete multiplication itself is dual to a checked coalgebra.
    generators=[AI[(1<<k,0,0,0)] for k in range(5) if (1<<k,0,0,0) in AI]
    for j in range(module.dim):
        for a in range(NA):
            for b in generators:
                lhs=module.act(module.action[j][a],b)
                rhs=xor_values(MUL[a][b],module.action[j])
                assert lhs==rhs,('module associativity',j,a,b)
    for a in range(NA):
        for b in range(NA):
            for c in generators:
                assert multiply(MUL[a][b],1<<c)==multiply(1<<a,MUL[b][c])

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--bottom',type=int,default=13)
    parser.add_argument('--top',type=int,default=24)
    parser.add_argument('--smax',type=int,default=6)
    parser.add_argument('--tmax',type=int,default=26)
    parser.add_argument('--algebra',choices=('a2','full'),default='a2')
    parser.add_argument('--algebra-cutoff',type=int,default=None,
                        help='For full: quotient by operations above this degree; Ext in stems <= cutoff-2 is exact.')
    parser.add_argument('--output',default=None)
    args=parser.parse_args();start=time.time()
    cutoff=args.algebra_cutoff if args.algebra_cutoff is not None else args.tmax
    report_stem_bound=cutoff-2 if args.algebra=='full' else args.tmax
    configure_algebra(args.algebra,cutoff)
    sphere=FiniteModule(0,0);target=FiniteModule(args.bottom,args.top)
    verify_algebra_and_module(sphere);verify_algebra_and_module(target)
    S=resolution(sphere,args.smax,args.tmax,'sphere')
    X=resolution(target,args.smax,args.tmax,'CP')
    F=comparison(X,S,[1]+[0]*(target.dim-1))
    report={'scope':'Ext only; no permanence or stable-homotopy inference',
            'algebra':args.algebra,'algebra_dimension':NA,'algebra_cutoff':cutoff,
            'guaranteed_full_Ext_stem_bound':cutoff-2 if args.algebra=='full' else None,
            'report_stem_bound':report_stem_bound,
            'bottom':args.bottom,'top':args.top,'smax':args.smax,'tmax':args.tmax,
            'sphere_Ext':{},'CP_Ext':{},'bottom_map':{},
            'sphere_h0':h0_products(S,report_stem_bound),'CP_h0':h0_products(X,report_stem_bound)}
    for s in range(args.smax+1):
        for t in range(args.tmax+1):
            if t-s>report_stem_bound:continue
            sg=[j for j,(d,v) in enumerate(S[s].gens) if d==t]
            xg=[j for j,(d,v) in enumerate(X[s].gens) if d==t]
            if sg:report['sphere_Ext'][f'{s},{t}']=len(sg)
            if xg:report['CP_Ext'][f'{s},{t}']=len(xg)
            if sg:
                rows=[]
                for j in sg:
                    pos=S[s].index[(j,0)]
                    rows.append([int(bool(F[s][k]&(1<<pos))) for k in xg])
                report['bottom_map'][f'{s},{t}']={'sphere_dimension':len(sg),'target_dimension':len(xg),'rows':rows}
    report['elapsed_seconds']=time.time()-start
    report['dependencies_sha256']={'c5_cobar_probe.py':hashlib.sha256((PRIOR/'c5_cobar_probe.py').read_bytes()).hexdigest()}
    report['self_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    out=Path(args.output) if args.output else Path(__file__).resolve().parents[2]/'build/auxiliary/c7_a2_minimal_resolution.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report,indent=2)+'\n')
    print('Target entries:',{key:report['bottom_map'].get(key) for key in ('4,24','5,25','6,26')},flush=True)
    print('Elapsed',report['elapsed_seconds'],'output',str(out),flush=True)

if __name__=='__main__':main()
