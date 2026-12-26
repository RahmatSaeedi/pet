# the six runs (4 to 12 minutes each with 14 threads); bin = folder with the data files (README)
M="run/mc.exe bin=bin geo=rod threads=14 n=200000 skip=20 act=100 xe=1.884e-8 v=1"
for s in 1 2; do
  $M trap=w  rods=            seed=$s mesh=out/w-out$s.mesh  axo=out/w-out$s.ax  > out/w-out$s.log
  $M trap=w  rods=0123 half=1 seed=$s mesh=out/w-half$s.mesh axo=out/w-half$s.ax > out/w-half$s.log
  $M trap=al rods=            seed=$s mesh=out/al-out$s.mesh axo=out/al-out$s.ax > out/al-out$s.log
done
