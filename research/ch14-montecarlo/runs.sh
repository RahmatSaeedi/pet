#!/bin/sh
# four states, four seeds each; argument: folder of the binary data files. About 75 minutes on 16 threads.
B=${1:-bin}; mkdir -p out
for s in 1 2 3 4; do for c in none eq peak peak-even; do
  x=""; [ $c = none ] || x="xe=xe-$c.txt"
  case $c in none) q=0;; eq) q=4;; peak) q=8;; peak-even) q=12;; esac
  ./run/mc.exe bin=$B geo=xcore threads=16 n=500000 skip=15 act=48 seed=$((s+q)) $x reg=out/reg-$c-$s.txt
done; done
