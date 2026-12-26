# run from the folder that holds run/ (program, data files); see README.md
XE=1.884e-8
M=./run/bin/mc.exe
for c in "w -" "al -" "w 0123" "w 0" "w 123" "w 01" "al 0123"; do set -- $c; r=$2; [ "$r" = "-" ] && r=""; $M bin=run geo=rod threads=8 n=200000 skip=20 act=100 trap=$1 rods=$r xe=$XE seed=5 mesh=out/m_$1_$r.txt >> out/runs1.txt; done
