"""Finite-motion check that the rod families stay parallel and square, and triangles-only freedom counts."""
import numpy as np
from tracks import *
rng=np.random.default_rng(3)
def dirs(x,o,rods):
    D=np.zeros((len(rods),3))
    for r,(a,k) in enumerate(rods):
        D[r,a]=1;D[r,(a+1)%3]=x[o+4*r+2];D[r,(a+2)%3]=x[o+4*r+3]
    return D/np.linalg.norm(D,axis=1)[:,None]
for n in (1,2):
  for nm in ('none','one end, one track','ends perpendicular dirs','both ends, same dir, linked'):
    x,FJ,o,t,nr,rods=system(n,.199,M[nm]); P0=x[:o].copy()
    v0=rng.normal(size=len(x))
    for st in range(25):
        N=null(FJ(x)[1]);v=N@(N.T@v0);v0=v/abs(v).max();y=x+.04*v0
        for _ in range(30):
            F,J=FJ(y)
            if abs(F).max()<1e-11:break
            y=y-np.linalg.lstsq(J,F,rcond=1e-9)[0]
        if abs(FJ(y)[0]).max()>1e-9: print('stop',st);break
        x=y
    D=dirs(x,o,rods);G=abs(D@D.T);a=np.array([r[0] for r in rods])
    same=a[:,None]==a
    print(n,nm,'worst parallel err deg',np.degrees(np.arccos(np.clip(G[same].min(),0,1))).round(5),'worst perp err deg',np.degrees(np.arcsin(G[~same].max())).round(5),'max move',abs(x[:o]-P0).max().round(2))
# joints only, no straight rods
for n in (1,2,3):
    x,FJ,o,t,nr,rods=system(n,.199,{});F,J=FJ(x);nb=o//3*2
    print(n,'triangles only internal dof',null(J[nb:,:o]).shape[1]-6)
