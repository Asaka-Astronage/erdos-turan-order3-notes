"""Matched finite test of cube and BCC rounding. Python 3, NumPy and a C++ compiler.
Run with --mac-ref path/to/et_order3_notes/rounded_witnesses.jsonl to cross-check
the original 40 cube trials. No updates are made to those records.
"""
import argparse, ctypes as ct, json, subprocess, tempfile
from pathlib import Path
from math import isqrt
import numpy as np
HERE=Path(__file__).resolve().parent
L=2*np.array([[1,-1,1],[1,1,-1],[-1,1,1]],dtype=np.int64)
J=np.array([[1,1,0],[0,1,1],[1,0,1]],dtype=np.int64)
assert np.array_equal(L@J,4*np.eye(3,dtype=np.int64))

def bcc(X,q):
    y=X@L.T
    a=4*((y+2*q)//(4*q))
    b=2+4*(y//(4*q))
    u=y-q*a
    v=y-q*b
    d=((u**2-v**2).sum(axis=1))
    # Distinct cosets have distinct first coordinates. Break ties by
    # lexicographic order of the residual, invariant under translations.
    r=np.where(((d<0)|((d==0)&(u[:,0]<v[:,0])))[:,None],u,v)
    assert (np.abs(r)<=2*q).all() and (np.abs(r).sum(axis=1)<=3*q).all()
    z=(y-r)@J.T
    assert (z%(4*q)==0).all()
    return z//(4*q)

def prime(n):
    while any(n%j==0 for j in range(2,isqrt(n)+1)):n+=1
    return n

def sample(p,N,counts,reference):
    q=prime(3*p)
    t=np.arange(q,dtype=np.int64)
    curve=np.column_stack((t,t*t%q,t*t*t%q))
    rng=np.random.default_rng(300001+p)
    trials=[]; rejects=[0,0]; same=0
    while len(trials)<N:
        while True:
            M=rng.integers(q,size=(3,3))
            if int(M[0]@np.cross(M[1],M[2]))%q:break
        u=rng.integers(q,size=3)
        src=(curve@M.T+u)%q
        a=((2*p*src+q)//(2*q))%p
        v=bcc(p*src,q)
        assert np.array_equal(bcc(p*src+q*curve,q),v+curve)
        b=v%p
        ok=[len(np.unique(w,axis=0))==q for w in (a,b)]
        rejects[0]+=int(not ok[0]);rejects[1]+=int(not ok[1])
        if all(ok):
            rec=[]
            for j,pts in enumerate((a,b)):
                inp=np.ascontiguousarray(pts[:3*p],dtype=np.int64)
                res=np.zeros(6,dtype=np.int64)
                assert counts(inp.ctypes.data,len(inp),p,res.ctypes.data)==0
                pair,tri,holes,energy,s2,s3=map(int,res)
                assert s2==(3*p)**2 and s3==(3*p)**3
                assert pair<=2*(2*q/p+1)**3 and tri<=6*(3*q/p+1)**3
                rec.append((energy-27**2*p**3,holes,pair,tri))
            trials.append(rec)
        if ok[0] and reference and same<len(reference):
            if not ok[1]:
                inp=np.ascontiguousarray(a[:3*p],dtype=np.int64)
                res=np.zeros(6,dtype=np.int64)
                assert counts(inp.ctypes.data,len(inp),p,res.ctypes.data)==0
                r=(int(res[3])-27**2*p**3,int(res[2]),int(res[0]),int(res[1]))
            else:r=rec[0]
            c,v,t=reference[same]
            assert c==r[1] and abs(v-r[0]/p**3)<1e-9 and t==r[3]
            same+=1
    if reference:assert same==len(reference)
    x=np.array(trials,dtype=np.int64)
    m=x.mean(axis=0);mx=x.max(axis=0)
    print(f"{p:3d} {q:3d} | {rejects[0]:2d} {rejects[1]:2d} | {m[0,0]/p**3:10.5f} {m[1,0]/p**3:10.5f} | {(x[:,1,0]<x[:,0,0]).sum():3d} | {m[0,1]:9.2f} {m[1,1]:9.2f} | {mx[0,2]} {mx[1,2]} | {mx[0,3]} {mx[1,3]}",flush=True)
    return same

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--mac-ref',type=Path)
    ap.add_argument('--trials',type=int,default=80)
    opt=ap.parse_args()
    refs={}
    if opt.mac_ref:
        for s in opt.mac_ref.read_text().splitlines():
            r=json.loads(s)
            refs[r['p']]=r['records']
    with tempfile.TemporaryDirectory() as d:
        path=str(Path(d)/'direct.so')
        subprocess.run(['c++','-O3','-std=c++17','-fPIC','-shared',str(HERE/'direct_counts.cpp'),'-o',path],check=True)
        f=ct.CDLL(path).ordered
        f.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p];f.restype=ct.c_int
        print(f'{opt.trials} matched collision-free frames per prime, columns in order: cube BCC.')
        print(' p   q  | rejected |    mean V             |wins |   mean holes        | pair | triple maxima')
        n=sum(sample(p,opt.trials,f,refs.get(p)) for p in (17,23,31,41,53,61,71,101))
        print(f'PASS. {n} earlier cube trials independently reproduced.' if n else 'PASS.')
if __name__=='__main__':
    assert __debug__
    main()
