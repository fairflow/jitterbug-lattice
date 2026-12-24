"""Perpendicular end tracks: freedoms over the whole motion, diagonal tracks, and rod tilt caused by bead play."""
import numpy as np
from tracks import *
import tracks
def sysx(n,u,ends,diag=()):
    """ends: list of (sign, coord fixed) ; diag: families with one 45deg track at + end"""
    x,FJ0,o,t,nr,rods=system(n,u,{'t':[(s,c,0) for s,c in ends]})
    m=len(x); extra=[]
    for a in diag:
        rs=[i for i,(f,k) in enumerate(rods) if f==a]
        # two rods one step apart diagonally: (k0,k1),(k0+2,k1+2) in half units
        pr=next((i,j) for i in rs for j in rs if rods[j][1][0]-rods[i][1][0]==2 and rods[j][1][1]-rods[i][1][1]==2)
        extra.append(pr)
    A=n*H/2
    def FJ(x):
        F,J=FJ0(x)
        for i,j in extra:
            row=np.zeros(m)
            for r,s in((j,1),(i,-1)):
                for q,w in((0,1),(1,-1)):
                    row[o+4*r+q]+=s*w; row[o+4*r+2+q]+=s*w*A
            F=np.append(F,row@x); J=np.vstack([J,row])
        return F,J
    return x,FJ,o,t,nr,rods
def internal(x,FJ,o):
    N=null(FJ(x)[1]);P=x[:o].reshape(-1,3)
    G=np.array([np.tile(np.eye(3)[q],len(P)) for q in range(3)]+[np.cross(np.eye(3)[q],P).ravel() for q in range(3)]).T
    NP=N[:o];nr=rk(NP)+6-rk(np.hstack([NP,G/np.linalg.norm(G,axis=0)]))
    return N.shape[1]-nr,nr
if __name__=='__main__':
    P_=[(1,1),(-1,0)]
    print('perpendicular ends (internal, rigid)')
    for n in(1,2,3):
        for u in(.05,.13,.199,.25,.309,.4,.45): print(n,u,internal(*[sysx(n,u,P_)[i] for i in(0,1,2)]))
    print('plus diagonal track on families')
    for d in((0,),(0,1),(0,1,2)):
        for u in(.1,.199,.25,.4):
            s=sysx(2,u,P_,d);print(d,u,internal(s[0],s[1],s[2]))
    # play: beads fit rods with lateral spring; edges, tracks exact. rms rod tilt for unit rms bead play
    print('rms tilt compliance (rad per unit bead play), modulo free motions, families avg')
    arr={'none':[], 'one end':[(1,1)],'perpendicular ends':P_,'parallel ends':[(1,1),(-1,1)],'crossed both':[(1,1),(1,0),(-1,1),(-1,0)]}
    for n in(2,3):
      for u in(.1,.199,.4):
        for k,e in arr.items():
            x,FJ,o,t,nr,rods=sysx(n,u,e);F,J=FJ(x);nb=o//3*2
            S=J[:nb];R=J[nb:];Z=null(R)          # rigid edges, exact tracks
            U,s,Vt=svd(S@Z,full_matrices=False);kp=s>1e-8*s[0]
            pin=Z@(Vt[kp].T/s[kp])@U[:,kp].T      # response to bead play
            idx=[o+4*r+q for r in range(nr) for q in(2,3)]
            T=pin[idx]
            # remove global rotation and soft motion: tilts of soft modes are pure rotation at this state
            if not e:
                ro=[]
                for q in range(3):
                    v=[]
                    for a,kk in rods:
                        w=np.cross(np.eye(3)[q],np.eye(3)[a]);v+=[w[(a+1)%3],w[(a+2)%3]]
                    ro.append(v)
                Q=np.linalg.qr(np.array(ro).T)[0];T=T-Q@(Q.T@T)
            print(n,u,k,'rms %.4f'%np.sqrt((T**2).sum()/nr),'worst rod %.4f'%np.sqrt((T**2).sum(1).reshape(-1,2).sum(1).max()))
