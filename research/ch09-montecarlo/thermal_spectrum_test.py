# thermal spectrum below 0.625 eV in a homogeneous medium: free-proton-gas kernel, 1/E source from above
import numpy as np, struct, sys
from math import erf, sqrt, pi
from numpy import exp
R=sys.argv[1]
def load(f):
    b=open(f,'rb').read(); n=struct.unpack('<i',b[8:12])[0]; a=np.frombuffer(b,'<f8',4*n+n,12).reshape(5,n); return a
U5=load(R+'/U235_294.bin'); U8=load(R+'/U238_294.bin')
from numpy import interp
verf=np.vectorize(erf)
kT=8.617333e-5*294
def solve(NH,Sa_of, ng=160, extra_xiS=0.0):
    # energy mesh, midpoint in lethargy from 1e-4 to 0.625
    ed=np.exp(np.linspace(np.log(1e-4),np.log(0.625),ng+1)); E=np.sqrt(ed[1:]*ed[:-1]); dE=np.diff(ed)
    sf=20.44
    x=np.sqrt(E/kT)
    # free gas A=1:  sigma_s(E->E') = sf/E * { erf(x') , E'<E ; exp(E/kT-E'/kT) erf(x) , E'>E }
    Ei,Ej=np.meshgrid(E,E,indexing='ij')
    K=np.where(Ej<=Ei, verf(np.sqrt(Ej/kT)), np.exp((Ei-Ej)/kT)*verf(np.sqrt(Ei/kT)))*sf/Ei
    # total scattering of the free gas (all E', also > 0.625)
    stot=sf*((1+1/(2*x*x))*verf(x)+np.exp(-x*x)/(x*sqrt(pi)))
    Sa=Sa_of(E)
    # source from epithermal 1/E flux, phi=1/E above cut: int_{Ec}^{inf} N sf/E' * 1/E' dE' = N sf /Ec
    S=NH*sf/0.625*np.ones(ng)*verf(x)
    # up-scatter above the cut returns: treat loss above cut as balanced by thermal 1/E continuation => use stot limited to kernel sum + leak
    A=np.diag(Sa+NH*stot)-NH*(K*dE[None,:]).T*(dE[:,None]/dE[:,None])
    # balance per unit E': phi(E')[Sa+Ss] = sum_E phi(E) K(E->E') dE + S
    A=np.diag(Sa+NH*stot)-NH*(K.T*dE[None,:])
    phi=np.linalg.solve(A,S)
    return E,dE,phi
v=lambda E: np.sqrt(0.0253/E)
def avg(E,dE,phi,s): return (s*phi*dE).sum()/(phi*dE).sum()
half=dict(m=.0255,c=.038,w=.1115,x=.0402); tot=sum(half.values())
NAl=.06026;NH0=.066856
def case(N5,N8,NAlm,label):
    fm=half['m']/tot; vw=(half['w']+.2561*half['x'])/tot; val=(half['c']+.7439*half['x'])/tot
    NH=NH0*vw; n5=N5*fm;n8=N8*fm;nal=NAl*val+NAlm*fm
    s5=lambda E: interp(E,U5[0],U5[2]+U5[3]); f5=lambda E: interp(E,U5[0],U5[3]); s8=lambda E: interp(E,U8[0],U8[2])
    Sa=lambda E: n5*s5(E)+n8*s8(E)+(NH*.3326+nal*.2315)*v(E)
    E,dE,phi=solve(NH,Sa)
    inv=avg(E,dE,phi,v(E)); a5=avg(E,dE,phi,s5(E)); F5=avg(E,dE,phi,f5(E)); a8=avg(E,dE,phi,s8(E))
    U=n5*a5+n8*a8; T=U+(NH*.3326+nal*.2315)*inv
    print(f"{label}: <1/v> {inv:.4f}  water Sa {NH0*.3326*inv:.5f}  s_a5 {a5:.1f} s_f5 {F5:.1f} alpha {a5/F5-1:.3f} s_a8 {a8:.3f}  f homogeneous {U/T:.4f}")
E,dE,phi=solve(NH0,lambda E: NH0*.3326*v(E)); print(f"pure water: <1/v> {avg(E,dE,phi,v(E)):.4f}  Sa {NH0*.3326*avg(E,dE,phi,v(E)):.5f}  (ANL 0.0190)")
case(2.2536e-3,8.9005e-3,3.8171e-2,'20 %'); case(1.849e-3,2.2314e-3,5.36910e-2,'45 %'); case(1.6179e-3,1.202e-4,5.7011e-2,'93 %')
