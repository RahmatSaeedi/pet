import sys,io,contextlib
import numpy as np
args=sys.argv[1:]
with contextlib.redirect_stdout(io.StringIO()):
    exec(open('py/fit.py').read())
Vt=8.1*7.7*60
rows={}
for f,d in zip(fs,D):
    src=P/d[1][:,6].sum(); fu=d[1][:,2].sum()/Vc*src; c=centre(d)[0]*src; cb=one(d)['c1']; t=d[2][:,:,2].sum()/Vt*src
    nv=d[2][:,:,3].sum()/Vt*src; nvt=d[2][:,:,4].sum()/Vt*src; ep=d[2][:,:,1].sum()/Vt*src
    cn=centre(d,3)[0]*src; cnt=centre(d,4)[0]*src
    rows[f]=dict(k=d[0][0],fuel=fu,centre=c,box=cb,trap=t,c_f=c/fu,b_f=cb/fu,t_f=t/fu,c_t=c/t,b_t=cb/t,nvc=cn/c,nvct=cnt/c,nvm=nv/t,nvmt=nvt/t,nv0c=cn,nv0m=nv,epi_m=ep/np.log(5530/.625),fm=nvt/(ep/np.log(5530/.625)))
base=[r for f,r in rows.items() if 'base' in f]; keys=list(base[0])
oth=[f for f in rows if 'base' not in f]
print(f'{"":6s}'+' mean         se(%)  one-run sd(%)  '+'  '.join(oth))
for k in keys:
    v=np.array([r[k] for r in base]); n=len(v)
    print(f'{k:6s} {v.mean():11.5g}  {100*v.std(ddof=1)/n**.5/v.mean():5.2f} {100*v.std(ddof=1)/v.mean():5.2f}   ',' '.join(f'{rows[f][k]:.5g} ({100*(rows[f][k]/v.mean()-1):+.2f}%)' for f in oth))
