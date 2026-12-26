"""Reviewer's own 2-D two-group solver (box scheme, harmonic faces) for the benchmark core.
Independent of companion/ch11. Full core, arbitrary rectangles, graded mesh."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
BU=[0,5,9.94,29.29,48.36]
FU=np.array([[1.448,.3069,6.935e-3,.1241,6.448e-3,.2287,2.374e-2],[1.449,.3074,6.899e-3,.1268,6.202e-3,.2198,2.376e-2],
[1.449,.3064,6.871e-3,.1243,5.955e-3,.2134,2.377e-2],[1.451,.3021,6.823e-3,.1123,4.957e-3,.1849,2.374e-2],[1.453,.2974,6.746e-3,.09726,3.909e-3,.1512,2.374e-2]])
W=np.array([1.1518,.16525,4.8763e-4,1.7799e-2,0,0,5.1658e-2])
G=np.array([1.4018,.88595,5.857e-6,1.9624e-4,0,0,2.216e-3])
def fuel(b): return np.array([np.interp(b,BU,FU[:,j]) for j in range(7)])
def mix(parts):
    r=sum(f*m for m,f in parts); r=np.array(r)
    for g in (0,1): r[g]=1/sum(f/m[g] for m,f in parts)
    return r
def cfe(b): return mix([(fuel(b),17/23),(W,6/23)])
AX,AY=8.1,7.7; BZ2=(np.pi/76)**2
BOOK=["W G G G G W","W 5 25 25 5 W","5 C 45 45 C 5","25 45 45 T 45 25","5 C 45 45 C 5","W 5 25 25 5 W","W G G G G W"]
TRUE=["W G G G G W","W 5 25 25 5 W","5 C 45 45 C 5","25 45 H* 45 25","5 C 45 45 C 5","W 5 25 25 5 W","W G G G G W"]
class Core:
    def __init__(s,layout="true",n=12,fresh=False,gr=G,wa=W,rod=None,cbu=25,uni=None,trapmat=None,bmap=None):
        # n = cells per half pitch *2 ; use half-pitch columns
        s.n=n
        rows=BOOK; nr,nc=7,6
        hc=2*nc # half-pitch columns
        ids=[]
        def tok(t): return t
        grid=[[None]*hc for _ in range(nr)]
        for r,row in enumerate(rows):
            for c,t in enumerate(row.split()):
                grid[r][2*c]=grid[r][2*c+1]=t
        if layout=="true":
            grid[3]=["25","25","45","45","45","T","T","45","45","45","25","25"]
        s.grid=grid
        h=n//2
        tx=3*n; ty=3*n
        NX=hc*h+2*tx; NY=nr*n+2*ty
        names=[]; mats=[]; role=np.zeros((NY,NX),int)
        def add(nm,m):
            if nm not in names: names.append(nm); mats.append(np.array(m,float))
            return names.index(nm)
        role[:]=add("water",wa)
        for r in range(nr):
            for c in range(hc):
                t=grid[r][c]
                if t=="W": k=add("corner",wa)
                elif t=="G": k=add("graphite",gr)
                elif t=="T": k=add("trap",wa if trapmat is None else trapmat)
                elif t=="C":
                    m=cfe(0 if fresh else (cbu if uni is None else uni))
                    cc=c//2
                    if rod is not None:
                        if rod[0]=="all" or (r,cc) in rod[0]:
                            m=m.copy(); m[2]+=rod[1][0]; m[3]+=rod[1][1]
                    k=add(f"C{r}{cc}",m)
                else:
                    b=0 if fresh else (float(t) if uni is None else uni); k=add(f"F{r}_{c//2 if layout!='true' else c}",fuel(b))
                # y up: row 0 top
                j0=ty+(nr-1-r)*n; i0=tx+c*h
                role[j0:j0+n,i0:i0+h]=k
        s.names,s.mats,s.role=names,mats,role
        s.dx=np.full(NX,AX/n); s.dy=np.full(NY,AY/n)
        s.x=-(6*AX/2+3*AX)+np.cumsum(s.dx)-s.dx/2; s.y=-(7*AY/2+3*AY)+np.cumsum(s.dy)-s.dy/2
        s.NX,s.NY=NX,NY
    def fields(s): return np.array(s.mats)[s.role]  # NY,NX,7
    def ops(s,add=None):
        M=s.fields().copy()
        if add is not None: M=M+add
        N=s.NX*s.NY; V=np.outer(s.dy,s.dx)
        idx=np.arange(N).reshape(s.NY,s.NX); R=[];C=[];X=[]
        for g in (0,1):
            D=M[:,:,g]; dg=(M[:,:,2+g]+(M[:,:,6] if g==0 else 0)+D*BZ2)*V
            hx,hy=s.dx[0],s.dy[0]
            cx=2*D[:,:-1]*D[:,1:]/(D[:,:-1]+D[:,1:])*hy/hx
            cy=2*D[:-1]*D[1:]/(D[:-1]+D[1:])*hx/hy
            dg[:,:-1]+=cx; dg[:,1:]+=cx; dg[:-1]+=cy; dg[1:]+=cy
            dg[:,0]+=2*D[:,0]*hy/hx; dg[:,-1]+=2*D[:,-1]*hy/hx; dg[0]+=2*D[0]*hx/hy; dg[-1]+=2*D[-1]*hx/hy
            o=g*N
            for a,b,c in ((idx[:,:-1],idx[:,1:],cx),(idx[:-1],idx[1:],cy)):
                R+= [a.ravel()+o,b.ravel()+o]; C+=[b.ravel()+o,a.ravel()+o]; X+=[-c.ravel(),-c.ravel()]
            R.append(idx.ravel()+o);C.append(idx.ravel()+o);X.append(dg.ravel())
        R.append(idx.ravel()+N);C.append(idx.ravel());X.append(-(M[:,:,6]*V).ravel())
        A=sp.csc_matrix((np.concatenate(X),(np.concatenate(R),np.concatenate(C))),shape=(2*N,2*N))
        F=sp.csr_matrix((np.concatenate([(M[:,:,4]*V).ravel(),(M[:,:,5]*V).ravel()]),(np.concatenate([idx.ravel()]*2),np.arange(2*N))),shape=(2*N,2*N))
        return A,F
    def solve(s,add=None,adj=True):
        A,F=s.ops(add); s.A,s.F=A,F
        lu=sl.splu(A)
        def it(tr):
            x=np.ones(A.shape[0]);k=1.
            for i in range(400):
                y=lu.solve((F.T@x) if tr else (F@x),trans='T' if tr else 'N')
                # Wielandt-free power
                kn=np.linalg.norm(y)/np.linalg.norm(x); e=np.max(abs(y/np.max(y)-x/np.max(x))); x=y/np.max(y)
                if abs(kn-k)<1e-11 and e<1e-9: break
                k=kn
            return kn,x
        s.k,s.phi=it(False)
        if adj: s.ka,s.adjf=it(True); s.P=s.adjf@(F@s.phi)
        return s
    def g(s,v,gr): N=s.NX*s.NY; return v[gr*N:(gr+1)*N].reshape(s.NY,s.NX)
    def at(s,v,gr,x,y):
        from scipy.interpolate import RegularGridInterpolator as RI
        return float(RI((s.y,s.x),s.g(v,gr))((y,x)))
    def mask(s,f): return np.isin(s.role,[i for i,n in enumerate(s.names) if f(n)])
    def grad(s,f):
        gy,gx=np.gradient(f,s.y,s.x); return gx,gy
H=60;HT=76
IZ=H/2+HT/2/np.pi*np.sin(np.pi*H/HT); AZ=1/IZ; CBAR=2*HT/np.pi/H*np.sin(np.pi*H/2/HT)
