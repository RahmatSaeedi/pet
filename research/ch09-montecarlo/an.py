import re,sys
for fn in sys.argv[1:]:
    cur=None;R=[]
    for l in open(fn):
        if '-> k' in l: cur=dict(name=l.split(' -> ')[0],k=float(re.search(r'k = ([\d.]+)',l)[1]),d={}); R.append(cur); cur['lk']=re.findall(r'(?:fast|epi|th) ([\d.]+)',l)
        elif cur is not None and l.startswith('  '):
            t=l.split(); cur['d'][(t[0],t[1])]={t[i]:float(t[i+1]) for i in range(2,len(t),2)}
    for c in R:
        d=c['d']; S=lambda g,q,m=None:sum(v[q] for (a,b),v in d.items() if b==g and (m is None or a in m))
        cell=('meat','clad','water','extra','homog')
        A3=sum(S('g3',q,cell) for q in('a5','c8','f8','oth')); U=sum(S('g3',q,cell) for q in('a5','c8','f8'))
        W={'meat':.0255,'clad':.038,'water':.1115,'extra':.0402}
        print(f"{c['name'][-46:]:46s} k {c['k']:.5f} f {U/A3:.4f} etaf {S('g3','nuF')/A3:.4f} U5epi {S('g2','a5'):.4f} U8epi {S('g2','c8')+S('g2','f8'):.4f} U8fast {S('g1','c8')+S('g1','f8'):.4f} U5fast {S('g1','a5'):.4f} oth1 {S('g1','oth'):.4f} oth2 {S('g2','oth'):.4f} th {S('g3','oth')+S('g3','a5')+S('g3','c8'):.4f} leak {c['lk']}")
        if ('meat','g3') in d and ('water','g3') in d:
            m=d[('meat','g3')]; w=d[('water','g3')]; print('      sig_a5 th x N:',m['a5']/m['flux'],' water Sa',w['oth']/w['flux'],' s8a g2',d[('meat','g2')]['c8']/d[('meat','g2')]['flux'])
