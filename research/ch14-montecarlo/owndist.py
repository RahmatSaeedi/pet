"""How much does the added worth depend on the distribution that the Monte Carlo took from the diffusion model?
Xenon and iodine are built again from the power and the thermal flux that the Monte Carlo itself found in each block
(mc-blocks.txt), and the diffusion model weighs both distributions. python owndist.py 2 mc-blocks.txt"""
import sys
exec(open('dist.py',encoding='utf8').read().split("def mlen")[0])
q=np.loadtxt(sys.argv[2]); p=np.zeros((6,5,5)); f=np.zeros((6,5,5))
for r in q: i=tuple(int(v) for v in r[:3]); p[i]=r[3]; f[i]=r[4]
ok=Vm>0; V=Vm/fm
def spread(b):                                     # atoms per block -> density field of the diffusion mesh
    z=np.zeros_like(X); d=np.where(ok,b/np.where(ok,V,1),0)
    for i,x in enumerate(cx):
        for j,y in enumerate(cy):
            if x<24.3 and y<19.25:
                for k in range(10): z[i,j,k]=d[int(x/4.05),int(y/3.85),k//2]*c.isf[i,j,k]
    return z
def worths(P_,T_,t):                               # fission share and relative thermal flux of the blocks
    Fi=P_/P_.sum()*block(fiss).sum(); ph_=np.where(ok,T_,0); ph_=ph_/((ph_*V).sum()/V.sum())*phibar
    Xe=np.where(ok,g*Fi/(lX+sX*1e-24*ph_),0); Io=gI*Fi/lI; a=Xe.sum()
    Xt=Xe*np.exp(-lX*t)+Io*lI/(lI-lX)*(np.exp(-lX*t)-np.exp(-lI*t)); w0=rho(spread(Xe)); return w0,rho(spread(Xt))-w0,Xt.sum()/a
t=8.4*3600
for nm,P_,T_ in(('diffusion',block(fiss),block(ph*c.isf)/np.where(ok,V,1)),('Monte Carlo',p,f/np.where(ok,V,1))):
    w,a,r=worths(P_,T_,t); print('power and flux of %-12s equilibrium %.0f pcm, added %.0f pcm, atoms ratio %.3f, per added atom / per equilibrium atom %.3f'%(nm,w*1e5,a*1e5,r,a/w/(r-1)))
