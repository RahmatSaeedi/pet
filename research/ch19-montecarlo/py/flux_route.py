"""Why does the route "nuclei x cross section x flux" give 15 per cent more than the power of Chapter 19? (chapter lesson b-source)

Reads the runs of research/ch17-montecarlo (argument 1: that folder), replaces one input of the route after the other by the value of the
Monte Carlo and prints the factors. Last line "product" against "book". Prints to standard output (results/flux-route.txt).
"""
import sys,re,numpy as np
R=sys.argv[1]
Vm=551*.051*6.3*60; Vc=25*7.7*8.1*60; V8=19.278
s0=587.0e-24*1.0
def load(r):
    fu=np.array([[float(x) for x in l.split()[2:]] for l in open(f'{R}/out/{r}.txt') if l.startswith('fu')])
    f={}
    try:
        for l in open(f'{R}/out/{r}.log'):
            m=re.match(r'\s+meat(\S+)\s+g(\d) flux (\S+) a5 (\S+) f5 (\S+) c8 (\S+) f8 (\S+)',l)
            if m: f[(m[1],int(m[2]))]=[float(m[i]) for i in (3,4,5,6,7)]
    except Exception as e: print(e)
    return fu,f
for r in ['base1','base2','base11','base12','poison','fresh']:
    fu,f=load(r)
    if not f: print(r,'no meat lines'); continue
    tot=sum(v[2]+v[4] for v in f.values()); f5=sum(v[2] for v in f.values()); f5t=sum(v[2] for k,v in f.items() if k[1]==3); f8=sum(v[4] for v in f.values())
    s=10e6*3.1e10/tot
    phi_cell=fu[:,2].sum()*s/Vc; nv0=fu[:,4].sum()*s/Vc
    phi_meat=sum(v[0] for k,v in f.items() if k[1]==3)*s/Vm
    Rt=f5t*s/Vm
    print(r,'tot %.5f  thermal share of f5 %.4f of all %.4f  f8 %.4f epi %.4f'%(tot,f5t/f5,f5t/tot,f8/tot,1-f5t/tot))
    print('  phi_cell<0.625 %.4g  nv0_cell %.4g  phi_meat %.4g  meat/cell %.4f  R_tot/Vm %.4g Rth %.4g'%(phi_cell,nv0,phi_meat,phi_meat/phi_cell,tot*s/Vm,Rt))
    print('  sigma_f 1-group thermal by class', {k:(v[2]/v[0]) for k,v in f.items() if k[1]==3}, {k:(v[1]-v[2])/v[2] for k,v in f.items() if k[1]==3},'alpha all',(sum(v[1] for v in f.values())-f5)/f5)
print('---- chain')
N=2.2536e21; s0=586.8e-24
fu,f=load('base1')
tot=sum(v[2]+v[4] for v in f.values()); f5t={k[0]:v[2] for k,v in f.items() if k[1]==3}; ph={k[0]:v[0] for k,v in f.items() if k[1]==3}
pl={'0.69':161,'0.83':206,'0.96':184}; ub={'0.69':.69,'0.83':.835,'0.96':.9611}; b={'0.69':.45,'0.83':.25,'0.96':.05}
E=10e6/(194.077*1.60218e-13); s=E/tot
Rtrue=tot*s/Vm; Rth=sum(f5t.values())*s/Vm
cell=fu[:,2].sum()*s/Vc; nv0=fu[:,4].sum()*s/Vc; meat=sum(ph.values())*s/Vm
mU=sum(pl[k]*ub[k] for k in pl)/551; mb=1-sum(pl[k]*b[k] for k in pl)/551
print('R total',Rtrue,'mean eff U235',mU,'mean remaining',mb)
phc={k:ph[k]*s/(pl[k]*19.278) for k in pl}; print('meat flux by class',phc)
cov=sum(pl[k]*ub[k]*phc[k] for k in pl)/551/(mU*meat)
sig=Rth/(N*mU*meat*cov)*1e24; print('one-group sigma_f<0.625 in meat b',sig)
print('cov',cov,'sig*phi/(s0 nv0meat if same v ratio as cell)',sig/586.8/(nv0/cell))
A=4.4719e13/cell; B=(3.1424e13/4.4719e13)/(nv0/cell); C1=cell/meat; C2=1/(sig/586.8/(nv0/cell)); C3=1/cov; D=mb/mU; Th=(Rth/Rtrue)/.9015
print('A ANL flux/MC',A,'B v conv',B,'C1 cell/meat',C1,'C2 g+hardening in meat',C2,'C3 cov',C3,'D Pu',D,'T',Th,'product',A*B*C1*C2*C3*D*Th, 'book',N*s0*3.1424e13*.758/.9015/Rtrue)
