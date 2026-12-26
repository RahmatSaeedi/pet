"""Distributions of xenon and iodine from the 3-D two-group diffusion model (xenon3d.py),
start-of-cycle map, averaged over half elements (4.05 x 3.85 cm) and 6 cm layers.
python dist.py M   -> xe-eq.txt, xe-peak.txt, xe-sat.txt, xe-peak-even.txt, xe-sat-even.txt, dist.txt"""
from xenon3d import *
phibar=4.4719e13; c=Core(0); P=c.P; F=lambda f1,f2:(P[4]*f1+P[5]*f2)/nu
k0,f1,f2=c.solve(0*vol); dS=0*vol; fu=c.isf>0
for it in range(10):
    sc=phibar/((f2*c.isf*vol).sum()/(c.isf*vol).sum()); fiss=F(f1,f2)*sc; ph=f2*sc
    X=g*fiss/(lX+sX*1e-24*ph)*fu; I=gI*fiss/lI; kE,f1,f2=c.solve(sX*1e-24*X)
Xd=lambda t:X*np.exp(-lX*t)+I*lI/(lI-lX)*(np.exp(-lX*t)-np.exp(-lI*t))
rho=lambda x:1/c.solve(sX*1e-24*x)[0]-1/k0
def block(a):      # atoms in each block of the octant
    out=np.zeros((6,5,5))
    for i,x in enumerate(cx):
        for j,y in enumerate(cy):
            if x<24.3 and y<19.25: 
                for k in range(10): out[int(x/4.05),int(y/3.85),k//2]+=a[i,j,k]*vol[i,j,k]
    return out
fm=.0255/.2152                                    # meat share of the plate lattice in the Monte Carlo model
Vm=block(c.isf*1.)*fm                             # meat volume of each block, cm3 per octant
# exact meat length of the Monte Carlo lattice in each x interval (plates are cut at the borders)
def mlen(a,b):
    p=.4304; h=.0255; return sum(max(0,min(b,n*p+h)-max(a,n*p-h)) for n in range(-1,140))
cs=8.1*3/23; R=np.ones((6,5,5))
for i in range(6):
    for j in range(5):
        a,b=4.05*i,4.05*i+4.05; w=b-a
        if (j+1)//2==1 and i in(2,3): a,b=(8.1+cs,12.15) if i==2 else (12.15,16.2-cs); w=b-a
        R[i,j,:]=mlen(a,b)/(w*fm)
VmMC=Vm*R; ok=Vm>0
W=lambda n,x,t: open(n,'w').write('# %s; atoms per barn-cm of meat; hx hy kz value\n'%t+''.join('%d %d %d %.6e\n'%(i,j,k,x[i,j,k]) for i,j,k in zip(*np.nonzero(ok))))
eq=X; wE=rho(eq); out=[]
POW=8*(fiss*vol).sum()/3.1e16; fac=10/POW     # the EIR constants with the mean flux of ANL give POW megawatt; all densities are scaled to 10 MW
def dens(x): b=block(x)*fac; d=np.zeros_like(b); d[ok]=b[ok]/Vm[ok]*1e-24; return d
dE=dens(eq); W('xe-eq.txt',dE,'equilibrium xenon by position, thermal flux 4.4719e13'); aE=(dE*VmMC).sum()
out.append('diffusion model, mesh parameter %d: k without xenon %.5f'%(m,k0)); out.append('power of the diffusion model at the mean thermal flux 4.4719e13: %.2f MW (3.1e16 fissions per MWs); all densities times %.4f'%(POW,fac)); out.append('%-12s worth %.0f pcm  atoms in the Monte Carlo core %.4e  mean density %.4e'%('equilibrium',wE*1e5,aE*8e24,aE/VmMC.sum()))
for nm,h in(('peak',8.4),('sat',14.)):
    x=Xd(h*3600); d=dens(x); a=(d*VmMC).sum(); u=ok*a/VmMC.sum(); W('xe-%s.txt'%nm,d,'xenon %.1f h after shutdown by position'%h); W('xe-%s-even.txt'%nm,u,'same atoms as xe-%s.txt spread evenly over the meat'%nm)
    w=rho(x); uu=c.isf*((x*vol).sum()/(c.isf*vol).sum()); w2=rho(uu)
    # the block averages of the diffusion model itself: what is lost by the averaging
    bl=np.zeros_like(x); db=np.where(ok,block(x)/np.where(ok,Vm/fm,1),0)
    for i,xx in enumerate(cx):
        for j,yy in enumerate(cy):
            if xx<24.3 and yy<19.25:
                for k in range(10): bl[i,j,k]=db[int(xx/4.05),int(yy/3.85),k//2]*c.isf[i,j,k]
    w3=rho(bl)
    out.append('%-12s worth %.0f pcm  added %.0f  same atoms evenly: added %.0f  with block averages: added %.0f  atoms ratio %.4f (block, MC lattice %.4f)'%(nm,w*1e5,(w-wE)*1e5,(w2-wE)*1e5,(w3-wE)*1e5,(x*vol).sum()/(X*vol).sum(),a/aE))
    out.append('             worth per added atom / worth per equilibrium atom: by position %.3f, evenly %.3f'%((w-wE)/wE/((x*vol).sum()/(X*vol).sum()-1),(w2-wE)/wE/((x*vol).sum()/(X*vol).sum()-1)))
q=block(fiss*1.); q=q/q.sum(); T_=block(ph*c.isf)/np.where(ok,Vm/fm,1)/phibar
open('diffusion-blocks.txt','w').write('# hx hy kz  share of the fissions  thermal flux/mean  xenon density equilibrium, peak (per barn-cm of meat)\n'+''.join('%d %d %d %.5e %.4f %.4e %.4e\n'%(i,j,k,q[i,j,k],T_[i,j,k],dE[i,j,k],dens(Xd(8.4*3600))[i,j,k]) for i,j,k in zip(*np.nonzero(ok))))
out.append('meat volume of the Monte Carlo core %.0f cm3 (nominal %.0f)'%(8*VmMC.sum(),8*Vm.sum()))
open('dist.txt','w').write('\n'.join(out)+'\n'); print('\n'.join(out))
