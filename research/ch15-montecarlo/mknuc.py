import numpy as np, struct, sys
from scipy.special import wofz
def fl(s):
    s=s.strip()
    if not s: return 0.
    if 'e' in s.lower(): return float(s)
    for i in range(len(s)-1,0,-1):
        if s[i] in '+-' : return float(s[:i]+'e'+s[i:])
    return float(s)
def res(f):
    rows=[l for l in open(f) if l[70:72]==' 2' and l[72:75]=='151']
    r=[[fl(l[11*i:11*i+11]) for i in range(6)] for l in rows]
    awr=r[0][1]; spi,ap=r[3][0],r[3][1]; nls=int(r[3][4]); out=[]; i=4
    for _ in range(nls):
        L=int(r[i][2]); nrs=int(r[i][5]); 
        if L==0: out+=r[i+1:i+1+nrs]
        i+=1+nrs
    return awr,spi,ap,np.array(out),int(r[2][3])
def cap(f,E,T=294.,xt=None):
    A,I,ap,R,lrf=res(f); k=8.617333e-5; s=np.zeros_like(E)
    for e0,J,g,gn,gg,gf in R:
        gJ=(2*J+1)/2/(2*I+1); gt=gn+gg
        s0=2.608e6/abs(e0)*((A+1)/A)**2*gJ*gn/gt   # at E0
        # capture sigma = s0*(gg/gt)*sqrt(E0/E)*psi with gamma_n ~ sqrt E
        D=np.sqrt(4*k*T*E/A)
        z=(E-e0+0.5j*gt)/D
        psi=np.sqrt(np.pi)/2*(gt/D)*np.real(wofz(z))
        s+=s0*gg/gt*np.sqrt(abs(e0)/E)*psi
    return s,A
def grid(fs):
    g=[np.geomspace(1e-5,2e7,3000)]
    for f in fs:
        A,I,ap,R,_=res(f)
        for r in R:
            if r[0]>0: 
                w=r[2]+np.sqrt(4*.0253*r[0]/A); g.append(r[0]+w*np.concatenate([-np.geomspace(.02,60,60)[::-1],[0],np.geomspace(.02,60,60)]))
    g=np.unique(np.concatenate(g)); return g[(g>=1e-5)&(g<=2e7)]
def write(out,A,E,el,cp):
    with open(out,'wb') as f:
        w=lambda a:f.write(np.asarray(a,dtype='<f8').tobytes()); i=lambda a:f.write(struct.pack('<i',a))
        z=np.zeros(len(E)); w([A]); i(len(E)); w(E);w(el);w(cp);w(z);w(z); i(0)
        i(2); w([1e-5,2e7]); i(4); f.write(np.asarray([0,2,4],dtype='<i4').tobytes()); w([-1,1,-1,1]);w([.5,.5,.5,.5]);w([0,1,0,1]); i(0)
def ri(E,s,a=.5,b=1e5):
    g=np.geomspace(a,b,400000); return np.trapezoid(np.interp(g,E,s),np.log(g))
if __name__=="__main__":
    d='dl/te/n-0'
    te=[d+'52_Te_123.endf',d+'52_Te_122.endf',d+'52_Te_125.endf']; ab=[.0089,.0255,.0707]
    E=grid(te); v=np.sqrt(.0253/E); tot=np.zeros_like(E)
    for f,a,s0 in zip(te,ab,(418.4,4.009,1.293)):
        s,A=cap(f,E); t=np.interp(.0253,E,s); print(f[-12:-5],'reson thermal',t,'RI',ri(E,s), 'peak',s.max())
        s=s+max(0,s0-t)*v*(E<1e3); print('   with 1/v',ri(E,s)); tot+=a*s
    tot+= (.0009*2.34+.0474*6.785+.1884*1.035+.3174*.214+.3408*.27)*v
    print('nat Te thermal',np.interp(.0253,E,tot),'RI',ri(E,tot)+1.0)
    write('nuc/TeN.bin',126.5,E,np.full(len(E),4.),tot)
    lu=[d+'71_Lu_176.endf',d+'71_Lu_175.endf']
    for f,o,s0 in zip(lu,('Lu176','Lu175'),(2100.,23.)):
        E=grid([f]); s,A=cap(f,E); t=np.interp(.0253,E,s); print(o,'thermal',t,'RI',ri(E,s)); 
        g=np.geomspace(1e-4,.6,20000); sg=np.interp(g,E,s)
        for T in (293.6,330,360):
            kT=8.617e-5*T; m=g*np.exp(-g/kT); gw=np.trapezoid(sg*m,g)/np.trapezoid(t*np.sqrt(.0253/g)*m,g); print('  g(T)',T,round(gw,4))
        s=s+max(0,s0-t)*np.sqrt(.0253/E); write(f'nuc/{o}.bin',A,E,np.full(len(E),6.),s)
