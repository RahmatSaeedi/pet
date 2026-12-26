import sys; sys.path.append(sys.argv[1]); sys.path.insert(0,sys.argv[2])
import numpy as np
from mknuc import res,cap,grid,write,ri
d='dl/nndc/'; N={'Ag107':(d+'n-047_Ag_107.endf',37.6),'Ag109':(d+'n-047_Ag_109.endf',90.3),'Cd113':(d+'n-048_Cd_113.endf',19964.),'In115':(d+'n-049_In_115.endf',202.)}
for k,(f,s0) in N.items():
    rows=[l for l in open(f) if l[70:72]==' 2' and l[72:75]=='151']; print(k,rows[2][:66]); print('  ',rows[4][:66],'n',res(f)[3].shape)
E=grid([v[0] for v in N.values()]); v=np.sqrt(.0253/E); S={}
for k,(f,s0) in N.items():
    s,A=cap(f,E); t=np.interp(.0253,E,s); R=ri(E,s); s=s+max(0,s0-t)*v*(E<1e4)
    # unresolved/fast tail: crude 1/v^.. continuation beyond resolved range
    S[k]=s; print(k,'A',A,'thermal from reson.',round(t,2),'used',round(np.interp(.0253,E,s),2),'RI',round(R,1),'->',round(ri(E,s),1),'peak',round(s.max()))
wAg,wIn,wCd=.805,.146,.049; M={'Ag':107.868,'In':114.818,'Cd':112.414}; NA=.602214; rho=9.32
nAg,nIn,nCd=rho*wAg*NA/M['Ag'],rho*wIn*NA/M['In'],rho*wCd*NA/M['Cd']; print('N',nAg,nIn,nCd)
smac=nAg*(.5184*S['Ag107']+.4816*S['Ag109'])+nIn*(.9571*S['In115']+.043*12*v)+nCd*(.1223*S['Cd113']+.4*v)
nt=nAg+nIn+nCd; print('Sigma_a(2200)',np.interp(.0253,E,smac))
for a,b in ((.0253e-1,.625),(.625,5531)):
    g=np.geomspace(a,b,200000); 
# fast capture tail ~0.1 b at 100 keV..
tail=.08*(1e5/np.maximum(E,1e5))**.7*(E>1e4)
write('run/AIC.bin',108.6,E,np.full(len(E),5.5),smac/nt+tail); print('nt',nt)
