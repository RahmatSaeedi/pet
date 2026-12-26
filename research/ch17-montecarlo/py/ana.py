import sys,numpy as np
P=10e6*3.1e10   # fissions/s at 10 MW (book's 3.1e10 fission per J)
def rd(f):
    fu=np.zeros((4,8));tr=np.zeros((7,7,8));sp=np.zeros(480);k=None
    for l in open(f):
        q=l.split()
        if q[0]=='k':k=float(q[1]),float(q[2])
        elif q[0]=='fu':fu[int(q[1])]=list(map(float,q[2:]))
        elif q[0]=='tr':tr[int(q[1]),int(q[2])]=list(map(float,q[3:]))
        else: sp[int(q[1])]=float(q[2])
    return k,fu,tr,sp
fs=sys.argv[1:]; D=[rd(f) for f in fs]
xe=[0,.5,1,1.5,2,2.5,3,4.05]; ye=[0,.5,1,1.5,2,2.5,3,3.85]
def one(d):
    k,fu,tr,sp=d; F=fu[:,6].sum()*1.0
    Vcore=25*8.1*7.7*60
    # fission rate from fuel tallies in core (f5+f8)
    src=P/F
    th=fu[:,2].sum()/Vcore; thm=fu[:,5].sum()/(25*8.1*7.7*10)
    def box(n,c):
        V=4*xe[n]*ye[n]*(60 if c<5 else 10); return tr[:n,:n,c].sum()/V
    Vt=8.1*7.7*60
    r=dict(k=k[0],fis=F,fuel_th=th*src,fuel_epi=fu[:,1].sum()/Vcore*src,fuel_fast=fu[:,0].sum()/Vcore*src,
     c1=box(2,2)*src,c05=box(1,2)*src,c15=box(3,2)*src, c1mid=box(2,5)*src, fuelmid=thm*src,
     ratio1=box(2,2)/th,ratio05=box(1,2)/th,ratio15=box(3,2)/th,ratmid=box(2,5)/thm,trapavg=tr[:,:,2].sum()/Vt*src,ravg=tr[:,:,2].sum()/Vt/th,
     nv0_all=box(2,3)*src,nv0_th=box(2,4)*src,epi_c=box(2,1)*src,fast_c=box(2,0)*src)
    r['mid/avg']=r['c1mid']/r['c1']; r['mid/avg fuel']=r['fuelmid']/r['fuel_th']
    return r
R=[one(d) for d in D]
for key in R[0]:
    v=np.array([r[key] for r in R]); print(f'{key:14s}',' '.join(f'{x:11.5g}' for x in v),'  mean %.5g  se%% %.2f'%(v.mean(),100*v.std(ddof=1)/len(v)**.5/v.mean() if len(v)>1 else 0))
