V="w,w,w;v,v,v;v,v,al;al,al,al;te,w,w;te,v,al;w+te*0.05,w,w;w+lu*0.000302,w,w"
G="g,g,g;v,v,v;v,v,al;al,al,al;te,g,g;te,v,al;g+te*0.05,g,g;g+lu*0.000302,g,g"
H="half=.761:.761:.761;1:1:1;1.0772:1.0772:1.0772"
M="nice -n 15 ./mcibin/mci.exe bin=../r09b/bin geo=core n=300000 skip=12"
$M act=60 site=0:0 "$H" n2=8000000 "vars=$V" spec=1 seed=21 > worth-P1-b.txt 2>&1
$M act=80 site=28.35:0 "$H" n2=8000000 "vars=$V" spec=1 seed=22 > worth-P4-b.txt 2>&1
$M act=80 site=4.05:23.1 "$H" n2=8000000 "vars=$G" base=g spec=1 seed=23 > worth-P3-b.txt 2>&1
nice -n 15 ./mcibin/mci.exe bin=../r09b/bin geo=core n=300000 skip=12 act=16 site=0:0 "half=4.04:3.84:29.9;4.041:3.841:29.95;4.05:3.85:30" n2=6000000 "vars=w,w,w;w*0.9,w*0.9,w*0.9" seed=24 > trap-water-b.txt 2>&1
