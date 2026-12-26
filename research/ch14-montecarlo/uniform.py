"""Reads results-uniform.txt: worth, share and their ratio for evenly spread xenon; thermal absorptions in the fuel; power by class."""
import re,numpy as np
t=open('results-uniform.txt').read().split('bin=../bin')[1:]; K=[]
for b in t:
    k,s=map(float,re.search(r'k = ([\d.]+) \+- ([\d.]+)',b).groups()); nu=xe=0; th={}; F={}
    for l in b.splitlines()[1:]:
        m=re.match(r'\s+(\S+)\s+g(\d) (.*)',l)
        if not m: continue
        v=m[3].split(); d=dict(zip(v[::2],map(float,v[1::2]))); nu+=d['nuF']; xe+=d['xe']
        if m[1].startswith('meat'): F[m[1]]=F.get(m[1],0)+d['nuF']
        if m[2]=='3': th[m[1]]=sum(d[x] for x in('a5','c8','oth','xe','v1'))
    meat=sum(v for q,v in th.items() if q.startswith('meat')); cell=meat+th['water']+th['clad']+th['extra']; K.append((k,s,xe/nu))
    w={'meat0.96':8,'meat0.83':6+4*17/23,'meat0.69':7}
    print('k %.5f +- %.5f  xenon share %.5f  thermal absorptions per fission neutron: meat %.3f, fuel cells %.3f; of 150: %.0f and %.0f ; power of the elements 5/25/45 %%: %s'%(k,s,xe/nu,meat,cell,150*meat,150*cell,' '.join('%.3f'%(F[q]/sum(F.values())*sum(w.values())/w[q]) for q in w)))
r=[(1e5/k,1e5*s/k**2) for k,s,_ in K]; e=np.hypot
W=r[1][0]-r[0][0]; sW=e(r[1][1],r[0][1]); print('equilibrium atoms evenly (1.88e-8): worth %.0f +- %.0f pcm, worth / share %.2f +- %.2f'%(W,sW,W/K[1][2]/1e5,sW/K[1][2]/1e5))
print('1.907 times as many atoms evenly: added worth %.0f +- %.0f pcm'%(r[2][0]-r[1][0],e(r[2][1],r[1][1])))
