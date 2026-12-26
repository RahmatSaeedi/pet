import sys,struct;sys.path.insert(0,'py')
from core2d import *
from scipy.interpolate import RegularGridInterpolator as RI
c=Core("true",12,fresh=True).solve(); f=c.g(c.adjf,0); R=RI((c.y,c.x),f,bounds_error=False,fill_value=0)
X=np.arange(0,60,1.);Y=np.arange(0,60,1.)
T=R(np.array(np.meshgrid(Y,X,indexing='ij')).transpose(1,2,0)); T/=T.max()
open('imp.bin','wb').write(struct.pack('<ii',len(X),len(Y))+X.tobytes()+Y.tobytes()+T.tobytes()); print(c.k,T[0,::4].round(3))
