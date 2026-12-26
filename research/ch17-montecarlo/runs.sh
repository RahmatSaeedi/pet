# the six runs of results-table.txt (about 8 minutes each with 8 threads)
M="run/mc.exe bin=bin geo=rod threads=8 n=200000 skip=20 trap=w rods="
for s in 1 2 11 12; do $M act=100 xe=1.884e-8 seed=$s trapout=out/base$s.txt v=1 > out/base$s.log; done
$M act=80 xe=1.884e-8 dva=0.003 seed=4 trapout=out/poison.txt v=1 > out/poison.log
$M act=80 xe=0 fresh=1 seed=3 trapout=out/fresh.txt v=1 > out/fresh.log
