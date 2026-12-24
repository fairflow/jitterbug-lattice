"""Extra checks on perpendicular end tracks.
1. Diagonal tracks: are the freedoms they leave the ones expected, near and far from the cubic state?
2. Freedom count for a 4x4x4 block, with the gap in the singular values that the count relies on."""
import numpy as np
from tracks import *
from perp import sysx, internal
P_=[(1,1),(-1,0)]
def sides(x,o,rods):
    """rod spacing measured along x, y, z, one step = one cell side (assumes parallel families)"""
    out=[]
    for ax in range(3):
        v=[]
        for r,(a,k) in enumerate(rods):
            for q in (0,1):
                if (a+1+q)%3==ax: v.append((a,q,k[q],x[o+4*r+q]))
        s=[]
        for fam in {(a,q) for a,q,_,_ in v}:
            pts=np.array([(kk/2,c) for a,q,kk,c in v if (a,q)==fam]); s.append(np.polyfit(pts[:,0],pts[:,1],1)[0])
        out.append((np.mean(s),np.ptp(s)))
    return np.array(out)
def walk(x,FJ,rng,steps=20,h=.05):
    v0=rng.normal(size=len(x))
    for st in range(steps):
        N=null(FJ(x)[1]);v=N@(N.T@v0);v0=v/abs(v).max();y=x+h*v0
        for _ in range(30):
            F,J=FJ(y)
            if abs(F).max()<1e-11:break
            y=y-np.linalg.lstsq(J,F,rcond=1e-9)[0]
        if abs(FJ(y)[0]).max()>1e-9: return x,st
        x=y
    return x,steps
if __name__=='__main__':
    rng=np.random.default_rng(5)
    print('2x2x2 from u = 0.13: cell sides after a finite random walk')
    for d in ((),(0,),(0,1),(0,1,2)):
        x,FJ,o,t,nr,rods=sysx(2,.13,P_,d); s0=sides(x,o,rods)[:,0]
        y,st=walk(x,FJ,rng); s=sides(y,o,rods)
        print('diagonal families',d,'steps',st,'before',s0.round(4),'after',s[:,0].round(4),'spread %.1e'%s[:,1].max(),'internal dof there',internal(y,FJ,o)[0])
    x,FJ,o,*_=system(4,.199,{'t':[(s,c,0) for s,c in P_]}); J=FJ(x)[1]
    s=np.linalg.svd(J,compute_uv=False); r=int((s>1e-8*s[0]).sum())
    print('4x4x4 perpendicular ends:',J.shape,'nullity',J.shape[1]-r,'internal',J.shape[1]-r-3,'smallest kept %.1e largest dropped %.1e'%(s[r-1],s[r] if r<len(s) else 0))
