import numpy as np, sys
from scipy.optimize import least_squares
kB=8.617333e-5
g=np.geomspace(1e-5,50,60000)
def s(E,e0,G,gnf):  # SLBW capture shape with Gn~sqrt(E)
    return np.sqrt(e0/E)/(((E-e0)*2/G)**2+1)
def wg(T,e0,G):
    sg=s(g,e0,G,0); s0=np.interp(.0253,g,sg); kT=kB*T; m=g*np.exp(-g/kT)
    return np.trapezoid(sg*m,g)/np.trapezoid(s0*np.sqrt(.0253/g)*m,g)
t={293.15:1.1581,373.15:1.2103,473.15:1.2360}
f=lambda p:[wg(T,*p)-v for T,v in t.items()]
r=least_squares(f,[.084,.1],x_scale=[.01,.01]); print(r.x,[wg(T,*r.x) for T in t],r.fun)
e0,G=r.x
for T in (293.6,300,313,330,350,373): print(T,round(wg(T,e0,G),4))
E=np.unique(np.concatenate([np.geomspace(1e-5,2e7,4000),np.linspace(.001,1,3000)]))
c=2.65e6*s(E,e0,G,0)/s(np.array([.0253]),e0,G,0)[0]
import struct
def write(out,A,E,el,cp):
    with open(out,'wb') as f:
        w=lambda a:f.write(np.asarray(a,dtype='<f8').tobytes()); i=lambda a:f.write(struct.pack('<i',a))
        z=np.zeros(len(E)); w([A]); i(len(E)); w(E);w(el);w(cp);w(z);w(z); i(0)
        i(2); w([1e-5,2e7]); i(4); f.write(np.asarray([0,2,4],dtype='<i4').tobytes()); w([-1,1,-1,1]);w([.5,.5,.5,.5]);w([0,1,0,1]); i(0)
write('bin/Xe135.bin',133.75,E,np.zeros_like(E),c)
write('bin/V1.bin',100.,E,np.zeros_like(E),np.sqrt(.0253/E))   # 1 b at 0.0253, 1/v
print('peak',c.max()/1e6)
