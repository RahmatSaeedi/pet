"""Two-group diffusion model of the benchmark core in three dimensions (one eighth of the core),
EIR group constants (TECDOC-233 App. F-3), start (5/25/45 %) or end of the cycle (10/30/50 %), xenon in every mesh cell.
python xenon3d.py 2      (mesh parameter; 2 takes about two minutes, 3 about five)
Prints, for both states: worth of equilibrium xenon, its share of the neutrons, power by burnup class and beside the trap,
and for times after a shutdown the added worth, with the atoms where they are and with the same atoms spread evenly."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sys
bu=[5,9.94,29.29,48.36]
T=np.array([[1.449,.3074,6.899e-3,1.268e-1,6.202e-3,2.198e-1,2.376e-2],[1.449,.3064,6.871e-3,1.243e-1,5.955e-3,2.134e-1,2.377e-2],[1.451,.3021,6.823e-3,1.123e-1,4.957e-3,1.849e-1,2.374e-2],[1.453,.2974,6.746e-3,9.726e-2,3.909e-3,1.512e-1,2.374e-2]])
g=.06538; gI=.0628; lI=2.9262e-5; lX=2.1066e-5; sX=1.7936e6; phX=lX/(sX*1e-24); nu=2.4298
def fuel(b):
    c=np.array([np.interp(b,bu,T[:,i]) for i in range(7)]); c[3]-=g*c[5]/nu*4.1e13/(4.1e13+phX); return c
wat=np.array([1.1518,.16525,4.8763e-4,1.7799e-2,0,0,5.1658e-2]); gra=np.array([1.4018,.88595,5.857e-6,1.9624e-4,0,0,2.216e-2])
axr=.8*wat+.2*0; axr[0]=1.1518/.8;axr[1]=.16525/.8
def ctl(b):
    f=fuel(b); c=.73913*f+.26087*wat; c[0]=1/(.73913/f[0]+.26087/wat[0]); c[1]=1/(.73913/f[1]+.26087/wat[1]); return c
def edges(segs):
    e=[0.]
    for L,n in segs: e+=list(e[-1]+L*np.arange(1,n+1)/n)
    return np.array(e)
m=int(sys.argv[1]) if len(sys.argv)>1 else 4
ex=edges([(4.05,m),(4.05,m),(8.1,2*m),(8.1,2*m),(20,12)]); ey=edges([(3.85,m),(7.7,2*m),(7.7,2*m),(7.7,2*m),(14,8)]); ez=edges([(30,10),(15,7),(12,4)])
cx,cy,cz=[(e[1:]+e[:-1])/2 for e in(ex,ey,ez)]; dx,dy,dz=[np.diff(e) for e in(ex,ey,ez)]
nx,ny,nz=len(cx),len(cy),len(cz); N=nx*ny*nz
def zone(x,y,eol):
    d=5*eol
    if y<3.85:
        if x<4.05: return 'T',0
        if x<16.2: return 'F',45+d
        if x<24.3: return 'F',25+d
    elif y<11.55:
        if x<8.1: return 'F',45+d
        if x<16.2: return 'C',25+d
        if x<24.3: return 'F',5+d
    elif y<19.25:
        if x<8.1: return 'F',25+d
        if x<16.2: return 'F',5+d
    elif y<26.95 and x<16.2: return 'G',0
    return 'W',0
def build(eol):
    P=np.zeros((7,nx,ny,nz)); isf=np.zeros((nx,ny,nz)); B=np.zeros((nx,ny,nz))
    for i,x in enumerate(cx):
        for j,y in enumerate(cy):
            t,b=zone(x,y,eol); c={'T':lambda:wat,'W':lambda:wat,'G':lambda:gra,'F':lambda:fuel(b),'C':lambda:ctl(b)}[t]()
            P[:,i,j,:10]=c[:,None]; P[:,i,j,10:17]=axr[:,None]; P[:,i,j,17:]=wat[:,None]
            if t in'FC': isf[i,j,:10]=1 if t=='F' else .73913; B[i,j,:10]=b
    return P,isf,B
vol=dx[:,None,None]*dy[None,:,None]*dz[None,None,:]
def lap(D):
    idx=np.arange(N).reshape(nx,ny,nz); R=[];C=[];V=[]; diag=np.zeros((nx,ny,nz))
    for ax,(d,A) in enumerate(((dx,dy[None,:,None]*dz[None,None,:]),(dy,dx[:,None,None]*dz[None,None,:]),(dz,dx[:,None,None]*dy[None,:,None]))):
        n=len(d); s=[None]*3; s[ax]=slice(None); dd=d[tuple(s)]*np.ones((nx,ny,nz)); r=dd/2/D
        a=[slice(None)]*3;b=[slice(None)]*3;a[ax]=slice(0,n-1);b[ax]=slice(1,n);a=tuple(a);b=tuple(b)
        AA=np.broadcast_to(A,[1 if q==ax else (nx,ny,nz)[q] for q in range(3)])
        G=AA/(r[a]+r[b]); diag[a]+=G;diag[b]+=G; R+=[idx[a].ravel(),idx[b].ravel()];C+=[idx[b].ravel(),idx[a].ravel()];V+=[-G.ravel()]*2
        l=[slice(None)]*3;l[ax]=slice(n-1,n);l=tuple(l); diag[l]+=AA/(r[l]+2.0)
    return sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),(N,N)),diag
class Core:
    def __init__(s,eol):
        s.P,s.isf,s.B=build(eol); P=s.P; s.L1,s.d1=lap(P[0]); s.L2,s.d2=lap(P[1]); s.M1=sl.splu((s.L1+sp.diags((s.d1+(P[2]+P[6])*vol).ravel())).tocsc()); s.phi=(np.ones(N),np.ones(N)); s.lastX=None
    def solve(s,dS,tol=1e-8):
        P=s.P; v=vol.ravel(); A2=(s.L2+sp.diags((s.d2+(P[3]+dS)*vol).ravel())).tocsc(); M2=sl.splu(A2)
        nf1=P[4].ravel()*v;nf2=P[5].ravel()*v;s12=P[6].ravel()*v; f1,f2=s.phi; S=nf1*f1+nf2*f2;S/=S.sum();k=1;kp=0
        for it in range(600):
            f1=s.M1.solve(S);f2=M2.solve(s12*f1);S2=nf1*f1+nf2*f2;kn=S2.sum();err=abs(kn-k);k=kn
            S=S2/kn
            if err<tol and it>8:break
        s.phi=(f1,f2); return k,f1.reshape(vol.shape),f2.reshape(vol.shape)
def run(eol,phibar):
    c=Core(eol); P=c.P; F=lambda f1,f2:(P[4]*f1+P[5]*f2)/nu
    k0,f1,f2=c.solve(0*vol); dS=0*vol
    for it in range(8):
        sc=phibar/((f2*c.isf*vol).sum()/(c.isf*vol).sum()); fiss=F(f1,f2)*sc; ph=f2*sc
        X=g*fiss/(lX+sX*1e-24*ph)*(c.isf>0); I=gI*fiss/lI; dS=sX*1e-24*X; k,f1,f2=c.solve(dS)
    share=(dS*f2*vol).sum()/((P[4]*f1+P[5]*f2)*vol).sum()
    W=1/k-1/k0
    print('EOL' if eol else 'BOL','k0 %.5f k %.5f worth %.0f share %.0f W %.3f ; one-group share %.0f ratio %.3f'%(k0,k,W*1e5,share*1e5,W/share,1e5*g/nu*phibar/(phibar+phX),W/(g/nu*phibar/(phibar+phX))))
    pw=fiss/( (fiss*vol).sum()/(c.isf*vol).sum())
    for b in sorted(set(c.B[c.isf>0])): q=(c.B==b)&(c.isf>0); print('   B',b,'power rel %.3f  th flux rel %.3f'%((pw*vol)[q].sum()/(vol*c.isf)[q].sum(),(ph*vol)[q].sum()/vol[q].sum()/phibar))
    # positions beside the trap (45h)
    q=np.zeros(vol.shape,bool); i=(cx>4.05)&(cx<8.1); j=cy<3.85; q[np.ix_(i,j,range(10))]=True; print('   half elements beside trap power rel %.3f'%((pw*vol)[q].sum()/vol[q].sum()), ' max',pw[c.isf>0].max())
    q2=np.zeros(vol.shape,bool); q2[np.ix_(cx<8.1,(cy>3.85)&(cy<11.55),range(10))]=True; print('   elements above/below trap %.3f ; six pos %.3f'%((pw*vol)[q2].sum()/vol[q2].sum(),(pw*vol)[q|q2].sum()/vol[q|q2].sum()))
    # uniform Xe of the same total
    tot=(dS*vol).sum(); u=(c.isf>0)*c.isf; ku,_,_=c.solve(u*tot/(u*vol).sum()); print('   uniform same atoms worth %.0f'%((1/ku-1/k0)*1e5))
    Xd=lambda t:(X*np.exp(-lX*t)+I*lI/(lI-lX)*(np.exp(-lX*t)-np.exp(-lI*t)))
    r=phibar/phX; kap=.96055*(1+r)*lX/(lI-lX); one=lambda t:(1+kap)*np.exp(-lX*t)-kap*np.exp(-lI*t)
    out=[]
    for h in (2,4,6,8.4,10,12,14,16,18,20,22,24,26,28,30,34,40,62):
        xt=sX*1e-24*Xd(h*3600); kt,_,_=c.solve(xt); kv,_,_=c.solve(u/(u*vol).sum()*(xt*vol).sum()); w=(1/kt-1/k0); ex=(w-W)*1e5; tot_=(Xd(h*3600)*vol).sum()/(X*vol).sum(); out.append((h,ex)); print('   t %5.1f h excess %.0f pcm ; chapter (1.5 x one-group) %.0f ; atoms ratio %.3f one-point %.3f ; worth ratio %.3f ; same atoms evenly %.0f'%(h,ex,1.5e5*g/nu*phibar/(phibar+phX)*(one(h*3600)-1),tot_,one(h*3600),w/W,(1/kv-1/k0-W)*1e5))
    h,e=np.array(out).T
    for x in ((142,239,500,724) if eol else (2083,1889,1500)):
        ii=[n for n in range(len(h)-1) if e[n]>x>=e[n+1]]; 
        if ii: n=ii[-1]; print('   reserve',x,'end of dead time %.1f h'%(h[n]+(e[n]-x)/(e[n]-e[n+1])*(h[n+1]-h[n])))
if __name__=='__main__': run(0,4.4719e13); run(1,4.7048e13)
