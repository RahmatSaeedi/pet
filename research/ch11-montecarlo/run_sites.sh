B="0:0:1:1:10:1:1:1;4.05:23.1:1:1:10:1:1:1;28.35:0:1:1:10:1:1:1"
nice -n 15 ./mcibin/mci.exe bin=../r09b/bin geo=core n=400000 skip=20 act=250 names=P1,P3,P4 "boxes=$B" acc=0.05 n0=1000000 gens=12 v=1 seed=11 > sites-a.txt 2>&1
nice -n 15 ./mcibin/mci.exe bin=../r09b/bin geo=core n=400000 skip=20 act=250 names=P1,P3,P4 "boxes=$B" acc=0.05 n0=1000000 gens=12 v=1 seed=12 > sites-b.txt 2>&1
