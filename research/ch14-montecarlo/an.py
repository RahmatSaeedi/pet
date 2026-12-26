"""Reads results-position.txt (and the region files in out/) and prints worths with standard errors.
python an.py results-position.txt [out]"""
import sys,re,numpy as np
L=open(sys.argv[1],encoding='utf8').read().splitlines(); k={}
for l in L:
    m=re.search(r'seed=(\d+)(?: xe=xe-(\S+)\.txt)?.*k = ([\d.]+) \+- ([\d.]+)',l)
    if m: k.setdefault(m[2] or 'none',[]).append((float(m[3]),float(m[4])))
R={}
print('state       runs   k        error from generations   error from the spread of the runs')
for c,v in k.items():
    a=np.array(v); n=len(a); s1=np.sqrt((a[:,1]**2).sum())/n; s2=a[:,0].std(ddof=1)/np.sqrt(n) if n>1 else 0
    R[c]=(a[:,0].mean(),max(s1,s2)); print('%-10s %3d  %.5f   %.5f   %.5f'%(c,n,a[:,0].mean(),s1,s2))
r=lambda c:(1e5/R[c][0],1e5*R[c][1]/R[c][0]**2)
def d(a,b): x,y=r(a),r(b); return x[0]-y[0],np.hypot(x[1],y[1])

ratio=float(re.search(r'peak .*MC lattice ([\d.]+)\)',open('dist.txt').read())[1])
for t,a,b in(('equilibrium xenon','eq','none'),('peak xenon by position, all','peak','none'),('added, by position','peak','eq'),('added, the same atoms evenly','peak-even','eq'),('by position minus evenly','peak','peak-even')): print('%-32s %5.0f +- %.0f pcm'%((t,)+d(a,b)))
# ratios with full error propagation by random sampling of the four k
rng=np.random.default_rng(1); z={c:1/(R[c][0]+R[c][1]*rng.standard_normal(400000)) for c in R}
E=z['eq']-z['none'];A=z['peak']-z['eq'];U=z['peak-even']-z['eq']
for t,q in(('added by position / added evenly',A/U),('worth per added atom / per equilibrium atom, by position',A/E/(ratio-1)),('worth per added atom / per equilibrium atom, evenly',U/E/(ratio-1))): print('%-58s %.3f +- %.3f'%(t,q.mean(),q.std()))
if len(sys.argv)>2:
    import glob
    def reg(c): return sum(np.loadtxt(f) for f in glob.glob(sys.argv[2]+'/reg-%s-[0-9]*.txt'%c))/len(glob.glob(sys.argv[2]+'/reg-%s-[0-9]*.txt'%c))
    q=np.loadtxt('diffusion-blocks.txt')
    for c in('none','eq','peak','peak-even'):
        a=reg(c); print('%-10s share of xenon in the neutrons %.5f ; thermal absorptions in the meat per fission neutron %.3f ; power of the elements 5/25/45 %%: '%(c,a[:,6].sum()/a[:,4].sum(),a[:,7].sum()),end='')
        w={1:8,2:6+4*17/23,3:7}; print(' '.join('%.3f'%(a[a[:,3]==i,4].sum()/a[:,4].sum()*sum(w.values())/w[i]) for i in w))
    a=reg('eq'); p=a[:,4]/a[:,4].sum(); assert (a[:,:3]==q[:,:3]).all()
    print('fission share of the %d blocks, Monte Carlo over diffusion: smallest %.3f, largest %.3f, standard deviation %.3f'%(len(p),(p/q[:,3]).min(),(p/q[:,3]).max(),np.sqrt((q[:,3]*(p/q[:,3]-1)**2).sum())))
    np.savetxt(sys.argv[2]+'/mc-blocks.txt',np.c_[a[:,:3],p,a[:,5]],fmt='%d %d %d %.5e %.5e',header='hx hy kz  share of the neutrons produced  thermal flux integral, equilibrium xenon')
