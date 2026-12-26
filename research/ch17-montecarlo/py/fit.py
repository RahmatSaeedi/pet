import sys,numpy as np
sys.argv=[sys.argv[0]]+sys.argv[1:]
exec(open('py/ana.py').read().split('R=[one')[0])
Vc=25*8.1*7.7*60
def av(a,b,k): # mean of x^(2k)
    return (b**(2*k+1)-a**(2*k+1))/((2*k+1)*(b-a))
def centre(d,c=2,zlen=60):
    k,fu,tr,sp=d
    rows=[];y=[]
    for i in range(7):
        for j in range(7):
            V=4*(xe[i+1]-xe[i])*(ye[j+1]-ye[j])*zlen
            X=[av(xe[i],xe[i+1],p)*av(ye[j],ye[j+1],q) for p,q in((0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(0,3),(2,1),(1,2))]
            rows.append((np.array(X),V,tr[i,j,c]/V))
    A=np.array([r[0] for r in rows]);W=np.array([r[1] for r in rows])**.5;y=np.array([r[2] for r in rows])
    b,*_=np.linalg.lstsq(A*W[:,None],y*W,rcond=None);res=(A@b-y)*W;s2=res@res/(49-10);cov=s2*np.linalg.inv((A*W[:,None]).T@(A*W[:,None]))
    # value at centre and mean over |x|,|y|<1
    return b[0],cov[0,0]**.5
for f,d in zip(fs,D):
    th=d[1][:,2].sum()/Vc; thm=d[1][:,5].sum()/(Vc/6); F=d[1][:,6].sum(); src=P/F
    c,s=centre(d);cm,sm=centre(d,5,10);cn,sn=centre(d,3);ce,se=centre(d,1)
    ft=d[1][:,2]
    print(f,'k',d[0],'ratio %.3f +- %.3f'%(c/th,s/th),'centre %.4g fuel %.4g'%(c*src,th*src),'mid ratio %.3f +- %.3f'%(cm/thm,sm/thm),'n v0 all %.4g; /phi2 %.4f'%(cn*src,cn/c),'epi %.4g'%(ce*src),'trapavg/fuel %.3f'%(d[2][:,:,2].sum()/(8.1*7.7*60)/th), 'trapavg %.4g'%(d[2][:,:,2].sum()/(8.1*7.7*60)*src))
