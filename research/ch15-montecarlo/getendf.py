import urllib.request,io,zipfile,sys
URL=sys.argv[1]; want=sys.argv[2].split(',')
class R(io.RawIOBase):
    def __init__(s,u):
        s.u=u; s.p=0
        r=urllib.request.urlopen(urllib.request.Request(u,method='HEAD',headers={'User-Agent':'python-client'})); s.n=int(r.headers['Content-Length'])
    def seekable(s):return True
    def readable(s):return True
    def tell(s):return s.p
    def seek(s,o,w=0):
        s.p={0:o,1:s.p+o,2:s.n+o}[w];return s.p
    def readinto(s,b):
        n=min(len(b),s.n-s.p)
        if n<=0:return 0
        r=urllib.request.urlopen(urllib.request.Request(s.u,headers={'Range':f'bytes={s.p}-{s.p+n-1}','User-Agent':'python-client'})).read()
        b[:len(r)]=r;s.p+=len(r);return len(r)
z=zipfile.ZipFile(io.BufferedReader(R(URL),1<<20))
for n in z.namelist():
    if any(w in n for w in want): print(n,z.getinfo(n).file_size); open(n.split('/')[-1],'wb').write(z.read(n))
