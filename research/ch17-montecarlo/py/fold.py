import sys,struct,numpy as np
exec(open('py/ana.py').read().split('R=[one')[0])
b=open('../r11b/nuc/Lu176.bin','rb').read();A=struct.unpack('<d',b[:8])[0];n=struct.unpack('<i',b[8:12])[0]
a=np.frombuffer(b,'<f8',3*n,12).reshape(3,n);E,s=a[0],a[2]
t=np.interp(.0253,E,s);print('A',A,'sigma(2200)',t)
def f2(ph_th,seff,sb,T=7*86400,s0=None):
    lam=1.2074314543e-6;w=ph_th*seff*1e-24;l=lam+ph_th*sb*1e-24;N0=6.02214076e20/175.9427
    return N0*w/(l-w)*(np.exp(-w*T)-np.exp(-l*T))*lam/1e12
for f,d in zip(fs,D):
    k,fu,tr,sp=d;src=P/fu[:,6].sum()
    e=10**(-5+(np.arange(480)+.5)/40); ph=sp/240*src
    # sub-bin average
    sg=np.array([np.mean(np.interp(10**(-5+(i+np.linspace(.02,.98,25))/40),E,s)) for i in range(480)])
    v=np.sqrt(.0253/e); th=e<.625
    r=(ph*sg).sum()*1e-24; nv=(ph*v).sum();nvt=(ph*v)[th].sum(); epi=(ph[(e>.625)&(e<5e3)]).sum()/np.log(5e3/.625)
    # g from thermal part: 
    g=(ph*sg)[th].sum()/(nvt*t)
    print(f,'R(Lu176) %.4g /s'%r,'phi2 %.4g'%ph[th].sum(),'nv0 th %.4g all %.4g'%(nvt,nv),'epi/leth %.3g f %.1f'%(epi,nvt/epi),'Rth share %.4f'%((ph*sg)[th].sum()/(ph*sg).sum()),'g_th %.4f'%g, 'sig_eff/thermal nv0: %.0f'%(r/nvt*1e24))
for ph in (1.60e14,1.579e14,.857*2.585e14,.857*2.481e14):
    for sb in (0,700,1000,1300): print('phi %.4g sb %d A %.4f'%(ph,sb,f2(ph,3720,sb)))
    e=1e-3;print('  S',np.log(f2(ph*(1+e),3720,1000)/f2(ph*(1-e),3720,1000))/(2*e),'S no cap',np.log(f2(ph*(1+e),3720,0)/f2(ph*(1-e),3720,0))/(2*e), 'S target rate',np.log(f2(ph,3720*(1+e),1000)/f2(ph,3720*(1-e),1000))/(2*e))
