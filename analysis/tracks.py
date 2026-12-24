"""Constraint model of the lattice with straight rods and end tracks; counts freedoms by numerical rank.
In each printed result trust the first tuple. In the second, ignore the last number (tilt): it linearises rotation."""
import numpy as np, itertools
from scipy.linalg import svd
H=4.0
def build(n,u):
    L=np.sqrt(6/(.5-u+2*u*u)); V={};P=[];R={};rods=[];bead=[];E=set()
    def rod(a,k):
        if (a,k) not in R: R[a,k]=len(rods); rods.append((a,k))
        return R[a,k]
    def vert(p,a):
        key=tuple(np.round(p,6))
        if key not in V:
            V[key]=len(P);P.append(p*L)
            b,c=(a+1)%3,(a+2)%3
            bead.append(rod(a,(round(p[b]*2),round(p[c]*2))))
        return V[key]
    off=(n-1)/2
    for c in itertools.product(range(n),repeat=3):
        c=np.array(c)-off
        for s in itertools.product((1,-1),repeat=3):
            X=vert(c+np.array([s[0]*u,0,s[2]*.5]),0)
            Y=vert(c+np.array([s[0]*.5,s[1]*u,0]),1)
            Z=vert(c+np.array([0,s[1]*.5,s[2]*u]),2)
            for e in((X,Y),(Y,Z),(X,Z)):E.add(tuple(sorted(e)))
    return L,np.array(P),rods,bead,sorted(E)
def system(n,u,mode):
    L,P,rods,bead,E=build(n,u);nv=len(P);nr=len(rods)
    tr={};T0=[];cons=[]
    def track(k,v):
        if k not in tr: tr[k]=len(T0);T0.append(v)
        return tr[k]
    # entry: (rod, end sign, coord 0=b 1=c, shared key)
    for r,(a,k) in enumerate(rods):
        for end,co,share in mode.get('t',[]):
            cons.append((r,end,co,track((a,end if not share else 0,co,k[co]),k[co]*L/2)))
    perp=[(i,j) for i in range(nr) for j in range(nr) if mode.get('perp') and (rods[j][0]-rods[i][0])%3==1]
    x0=np.concatenate([P.ravel(),np.array([[k[0]*L/2,k[1]*L/2,0,0] for a,k in rods]).ravel(),T0])
    o=3*nv;t=o+4*nr
    def FJ(x):
        F=[];J=[]
        def add(f,d):
            row=np.zeros(len(x))
            for i,v in d: row[i]+=v
            F.append(f);J.append(row)
        for v,r in enumerate(bead):
            a=rods[r][0]
            for q in(0,1):
                b=3*v+(a+1+q)%3; c=o+4*r+q; d=c+2
                add(x[b]-x[c]-x[d]*x[3*v+a],[(b,1),(c,-1),(d,-x[3*v+a]),(3*v+a,-x[d])])
        for i,j in E:
            D=x[3*i:3*i+3]-x[3*j:3*j+3]
            add(D@D-6,[(3*i+q,2*D[q]) for q in range(3)]+[(3*j+q,-2*D[q]) for q in range(3)])
        for r,e,co,k in cons:
            c=o+4*r+co;add(x[c]+e*n*H/2*x[c+2]-x[t+k],[(c,1),(c+2,e*n*H/2),(t+k,-1)])
        for i,j in perp:
            # i axis a, j axis a+1
            A=o+4*i+2;B=o+4*j+2
            add(x[A]+x[B+1]+x[A+1]*x[B],[(A,1),(B+1,1),(A+1,x[B]),(B,x[A+1])])
        return np.array(F),np.array(J)
    return x0,FJ,o,t,nr,rods
def null(J):
    U,s,Vt=svd(J,full_matrices=True);r=(s>1e-8*s[0]).sum();return Vt[r:].T
def rk(M): 
    return 0 if M.size==0 else int((np.linalg.svd(M,compute_uv=False)>1e-7).sum())
def report(n,u,mode,rng):
    x,FJ,o,t,nr,rods=system(n,u,mode);out=[]
    for it in range(2):
        F,J=FJ(x);assert abs(F).max()<1e-8,abs(F).max()
        N=null(J)
        P=x[:o].reshape(-1,3)
        rig=[np.tile(np.eye(3)[q],len(P)) for q in range(3)]+[np.cross(np.eye(3)[q],P).ravel() for q in range(3)]
        G=np.array(rig).T
        NP=N[:o]; rigid=N.shape[1]-0
        # rigid motions contained in projection
        rP=rk(NP); both=rk(np.hstack([NP/1,G/np.linalg.norm(G,axis=0)])); nrig=rP+6-both
        dirs=np.array([o+4*r+q for r in range(nr) for q in(2,3)])
        # relative tilt: rod direction change modulo global rotation
        ro=[]
        for q in range(3):
            v=[]
            for a,k in rods:
                w=np.cross(np.eye(3)[q],np.eye(3)[a]);v+=[w[(a+1)%3],w[(a+2)%3]]
            ro.append(v)
        ro=np.array(ro).T; tilt=rk(np.hstack([N[dirs],ro]))-3
        out.append((N.shape[1]-nrig,nrig,tilt))
        if it==0:
            for st in range(4):
                N=null(FJ(x)[1]);v=N@(N.T@rng.normal(size=len(x)));x=x+.04*v/abs(v).max()
                for _ in range(30):
                    F,J=FJ(x)
                    if abs(F).max()<1e-11:break
                    x=x-np.linalg.lstsq(J,F,rcond=1e-9)[0]
                if abs(FJ(x)[0]).max()>1e-8: out.append('newton fail');return out
    return out
M={'none':{},
'one end, one track':{'t':[(1,1,0)]},
'both ends, same dir, independent':{'t':[(1,1,0),(-1,1,0)]},
'both ends, same dir, linked':{'t':[(1,1,1),(-1,1,1)]},
'ends perpendicular dirs':{'t':[(1,1,0),(-1,0,0)]},
'one end crossed':{'t':[(1,1,0),(1,0,0)]},
'both ends crossed, independent':{'t':[(1,1,0),(1,0,0),(-1,1,0),(-1,0,0)]},
'both ends crossed, linked':{'t':[(1,1,1),(1,0,1),(-1,1,1),(-1,0,1)]},
'perp connectors':{'perp':1}}
if __name__=='__main__':
    rng=np.random.default_rng(1)
    print('internal dof, rigid motions, relative tilt dims: [at symmetric pt] [after random finite move]')
    for n in(1,2,3):
        for k,m in M.items(): print(n,k,report(n,.199,m,rng),flush=True)
