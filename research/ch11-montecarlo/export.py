import sys; sys.path.insert(0,'site')
import h5py,numpy as np,struct
def col(g,mt,T,n):
    k=f'reaction_{mt:03d}'
    if k not in g['reactions']: return None
    q=g['reactions'][k]
    if T not in q: return None
    d=q[T]['xs']; a=np.zeros(n); i=int(d.attrs['threshold_idx']); a[i:i+len(d)]=d[:]; return a
def ex(nuc,T,out):
    g=h5py.File(f'dl/{nuc}.h5')[nuc]; E=g['energy'][T][:]; n=len(E)
    z=np.zeros(n)
    el=col(g,2,T,n)
    cap=z.copy()
    for mt in (102,103,104,105,106,107,108,109,111,112):
        c=col(g,mt,T,n)
        if c is not None: cap+=c
    if col(g,103,T,n) is None: # partials
        for mt in list(range(600,650))+list(range(800,850)):
            c=col(g,mt,T,n)
            if c is not None: cap+=c
    fis=col(g,18,T,n); fis=z if fis is None else fis
    n2n=z.copy()
    for mt in (16,17,11,24,30,41):
        c=col(g,mt,T,n)
        if c is not None:n2n+=c
    lev=[]
    for mt in list(range(51,92))+[22,28]:
        c=col(g,mt,T,n)
        if c is not None: lev.append((mt,float(g['reactions'][f'reaction_{mt:03d}'].attrs['Q_value']),c))
    d=g['reactions']['reaction_002']['product_0']['distribution_0']['angle']
    ae=d['energy'][:]; off=d['mu'].attrs['offsets']; mu=d['mu'][:]
    with open(out,'wb') as f:
        w=lambda a:f.write(np.asarray(a,dtype='<f8').tobytes())
        i=lambda a:f.write(struct.pack('<i',a))
        w([g.attrs['atomic_weight_ratio']]); i(n); w(E);w(el);w(cap);w(fis);w(n2n)
        i(len(lev))
        for mt,Q,c in lev:
            k=int(np.argmax(c>0)); k=max(k-1,0); i(mt); w([Q]); i(k); w(c[k:])
        i(len(ae)); w(ae); i(mu.shape[1]); f.write(np.asarray(list(off)+[mu.shape[1]],dtype='<i4').tobytes()); w(mu[0]);w(mu[1]);w(mu[2])
        if fis.any():
            p=g['reactions']['reaction_018']['product_0']; y=p['yield'][:]
            # total nu: sum products that are neutrons
            Eg=np.unique(np.concatenate([y[0],[1e-5,2e7]])); tot=np.zeros(len(Eg))
            for nm in g['reactions']['reaction_018']:
                if not nm.startswith('product'): continue
                pp=g['reactions']['reaction_018'][nm]
                if pp.attrs['particle']!=b'neutron': continue
                yy=pp['yield'][:]
                tot+=np.interp(Eg,yy[0],yy[1]) if yy.ndim==2 else yy[0]
            dd=p['distribution_0']['energy']['distribution']; o=list(dd.attrs['offsets'])+[dd.shape[1]]
            e0=p['distribution_0']['energy']['energy'][:]
            k=0 if nuc=='U235' else int(np.argmin(abs(e0-2e6)))
            t=dd[:,o[k]:o[k+1]]
            i(len(Eg)); w(Eg); w(tot); i(t.shape[1]); w(t[0]); w(t[1]); w(t[2])
            print(nuc,'nu0',tot[0], 'nu 2MeV',np.interp(2e6,Eg,tot), 'chi at',e0[k], 'interp',dd.attrs['interpolation'][k])
        else: i(0)
    print(nuc,T,n,len(lev),'el(.0253)',np.interp(.0253,E,el),'cap',np.interp(.0253,E,cap),'fis',np.interp(.0253,E,fis))
for n in ('H1','O16','Al27','C12','U235','U238'): ex(n,'294K',f'bin/{n}_294.bin')
ex('U238','600K','bin/U238_600.bin'); ex('U235','600K','bin/U235_600.bin')
g=h5py.File('dl/c_H_in_H2O.h5')['c_H_in_H2O/294K/inelastic']
x=g['xs'][:]; eo=g['distribution/energy_out'][:]; mo=g['distribution/mu_out'][:]; print('skewed',g['distribution/skewed'][()], x[:,0],x[:,-1])
with open('bin/hh2o.bin','wb') as f:
    f.write(struct.pack('<iii',*mo.shape)); 
    for a in (x[0],x[1],eo,mo): f.write(np.asarray(a,'<f8').tobytes())
