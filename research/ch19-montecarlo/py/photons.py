"""Who absorbs the gammas of fission and capture? A small photon Monte Carlo of the homogenised core in water (Chapter 19).

Rough estimate: box 42.1 x 38.5 x 60 cm with the partial densities of water, aluminium and uranium, in water; source a chopped cosine;
Compton (Klein-Nishina), photoelectric effect, pair production; coefficients typed from the NIST tables; electrons deposit where they
are made; no graphite, no trap. Energies for one fission in MeV (Chapter 23). Prints to standard output (results/photons.txt).
"""
import numpy as np
rng=np.random.default_rng(5); me=.511
EU=np.array([.01,.05,.1,.12,.15,.2,.3,.4,.5,.6,.8,1.,1.5,2,3,4,5,6,8,10]); 
MU=np.array([180,11.2,1.95,4.9,2.59,1.298,.5192,.2922,.1976,.1490,.1016,.07896,.05587,.04878,.04447,.04392,.04463,.0455,.0479,.0506])
EA=np.array([.01,.015,.02,.03,.05,.08,.1,.2,10]); PA=np.array([26.,7.7,3.1,.88,.18,.04,.018,.002,1e-5])   # Al photoelectric
EW=np.array([.01,.02,.03,.05,.1,10]);PW=np.array([4.9,.54,.15,.027,.0028,1e-6])
pairE=np.array([1.022,1.5,2,3,4,5,6,8,10]); pAl=np.array([0,.0001,.0007,.0021,.0038,.0053,.0066,.0091,.0112])*1.0; pW=pAl*.555*7.2/13*1.0
def kn(E):
    a=E/me; return 2*np.pi*.28179**2*((1+a)/a**2*(2*(1+a)/(1+2*a)-np.log(1+2*a)/a)+np.log(1+2*a)/2/a-(1+3*a)/(1+2*a)**2)  # barn*.1 (r_e^2=.0794 b)
def lg(x,X,Y): return np.exp(np.interp(np.log(x),np.log(X),np.log(np.maximum(Y,1e-9))))
NA=.60221
rho=dict(w=.566,Al=1.053,U=.5211); ZA=dict(w=.5551,Al=.4818,U=.3866)
X,Y,Z=42.1,38.5,60
def macro(E,core):
    s=kn(E)*NA  # cm2 per mol electrons (kn in barn)
    cU=s*ZA['U']; pU=np.maximum(lg(E,EU,MU)-cU,0)
    r={}
    if core: d=rho
    else: d=dict(w=.993,Al=0,U=0)
    C=np.array([d['w']*ZA['w'],d['Al']*ZA['Al'],d['U']*ZA['U']])[:,None]*s
    Ph=np.array([d['w']*lg(E,EW,PW),d['Al']*lg(E,EA,PA),d['U']*pU])
    Pp=np.array([d['w']*np.interp(E,pairE,pW),d['Al']*np.interp(E,pairE,pAl),0*E])
    return C,Ph,Pp
def run(src,n=200000):
    E=src(n); E0=E.sum(); 
    # source shape: chopped cosine in all directions
    def cosp(L,Le,n):
        out=np.empty(0)
        while len(out)<n:
            x=(rng.random(2*n)-.5)*L; out=np.append(out,x[rng.random(2*n)<np.cos(np.pi*x/Le)])
        return out[:n]
    p=np.stack([cosp(X,X+20,n),cosp(Y,Y+20,n),cosp(Z,76,n)],1)
    mu=2*rng.random(n)-1;ph=2*np.pi*rng.random(n);q=np.sqrt(1-mu**2);u=np.stack([q*np.cos(ph),q*np.sin(ph),mu],1)
    dep=np.zeros(4); half=np.array([X,Y,Z])/2
    for it in range(400):
        if len(E)==0: break
        # delta tracking with majorant
        C1,P1,Q1=macro(E,True);C2,P2,Q2=macro(E,False); s1=(C1+P1+Q1).sum(0); s2=(C2+P2+Q2).sum(0); sm=np.maximum(s1,s2)
        p=p+u*(-np.log(rng.random(len(E)))/sm)[:,None]
        inside=(np.abs(p)<half).all(1); far=(np.abs(p)>half+60).any(1); st=np.where(inside,s1,s2)
        real=(rng.random(len(E))<st/sm)&~far
        dep[3]+=E[far].sum()
        Ct=np.where(inside,C1,C2);Pt=np.where(inside,P1,P2);Qt=np.where(inside,Q1,Q2)
        w=np.concatenate([Ct,Pt,Qt])/st; cw=np.cumsum(w,0); k=(rng.random(len(E))[None]>cw).sum(0).clip(0,8)
        mat=k%3; typ=k//3; kill=far.copy()
        a=real&(typ==1)
        def add(m,e):
            for j in range(3): dep[j]+=e[m&inside&(mat==j)].sum()
            dep[3]+=e[m&~inside].sum()
        add(a,E); kill|=a
        pr=real&(typ==2); add(pr,E-1.022); 
        # annihilation photons: follow one with double weight approx -> treat as local photon pair: replace by one photon .511 with weight 2
        c=real&(typ==0)
        if 'W' not in locals(): W=np.ones(len(E))
        # Compton sampling (Kahn)
        idx=np.where(c)[0]; Ei=E[idx]; al=Ei/me; xn=np.empty(len(idx)); todo=np.arange(len(idx))
        while len(todo):
            A=al[todo]; r1,r2,r3=rng.random((3,len(todo))); b=r1<(1+2*A)/(9+2*A); x=np.where(b,1+2*A*r2,(1+2*A)/(1+2*A*r2)); ct=1-(x-1)/A
            ok=np.where(b,r3<=4*(1/x-1/x**2),r3<=.5*((1-(x-1)/A)**2+1/x)); xn[todo[ok]]=x[ok]; todo=todo[~ok]
        En=Ei/xn; e=np.zeros(len(E)); e[idx]=Ei-En; add(c,e); ct=1-(xn-1)/al
        newE=E.copy(); newE[idx]=En
        ui=u[idx]; st_=np.sqrt(np.maximum(0,1-ct**2)); fi=2*np.pi*rng.random(len(idx)); aa=np.where(np.abs(ui[:,2])<.99,0,1)
        t=np.zeros_like(ui); t[np.arange(len(idx)),np.where(aa==0,2,0)]=1; v1=np.cross(ui,t); v1/=np.linalg.norm(v1,axis=1)[:,None]; v2=np.cross(ui,v1)
        u=u.copy(); u[idx]=ui*ct[:,None]+v1*(st_*np.cos(fi))[:,None]+v2*(st_*np.sin(fi))[:,None]
        # pair: two new photons
        ii=np.where(pr)[0]; m=len(ii)
        if m:
            mu=2*rng.random(m)-1;ph=2*np.pi*rng.random(m);q=np.sqrt(1-mu**2);uu=np.stack([q*np.cos(ph),q*np.sin(ph),mu],1); newE[ii]=.511; u[ii]=uu
        low=newE<.012; add(low&~kill,newE); kill|=low
        keep=~kill; pe=p[ii] if m else np.empty((0,3)); 
        E=np.append(newE[keep],np.full(m,.511)); p=np.concatenate([p[keep],pe]); u=np.concatenate([u[keep],-u_[ii] if False else (-uu if m else np.empty((0,3)))])
    return dep/E0
def fis(n): # prompt-fission-like: exp(-1.1E) above .5, flat below ; mean ~1
    e=-np.log(rng.random(3*n))/1.1+.25; return e[e<8][:n]
def dl(n): e=-np.log(rng.random(3*n))/1.25+.2; return e[e<6][:n]
def mono(E): return lambda n: np.full(n,E)
def casc(Q,m): return lambda n:np.minimum(-np.log(rng.random(n))*m+.1,Q)
S=dict(prompt=(7.281,fis),delayed=(6.33,dl),capU=(2.166,casc(5,1.2)),capH=(.2404,mono(2.2246)),capAl=(.4706+.108,casc(7.7,3.)))
tot=np.zeros(4)
for k,(E,s) in S.items():
    d=run(s); tot+=E*d; print(k,'mean E',s(100000).mean().round(2),'share water,Al,U,outside',d.round(3),d.sum().round(3))
print('MeV water,Al,U(meat),outside',tot.round(2),tot.sum())
E=tot
for fAl in (.60,.75,):  # share of core Al that is in plates over the meat (clad+meat Al) ; rest = side plates, margins
    for bw in (.05,.15):
        pl=169.13+6.5*(1-bw)+E[2]+E[1]*fAl
        print('Al in plates',fAl,'beta to water',bw,'plates MeV',pl.round(2),' /194.08',(pl/194.077).round(3),'/199.08',(pl/199.08).round(3),'/201.3',(pl/201.3).round(3))
