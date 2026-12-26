# Monte Carlo check of the benchmark lattice (Chapter 9, 2026-12-11)

Written by the physicist reviewer of Chapter 9; two cases repeated by the coordinator with other random seeds
(20 % fuel 1.6560 ± 0.0008, 93 % fuel 1.7403 ± 0.0009) and the loading series run again for the record.

| File | What it holds |
|---|---|
| `Program.cs`, `mc.csproj` | continuous-energy Monte Carlo (C#, .NET 10): plate half-cell with four regions, homogeneous mixture, bare box, full core with flux trap, water and graphite |
| `getendf.py`, `export.py` | read the cross-section library and write the small binary files that the program reads |
| `an.py` | turns the tallies into f, ηf and the absorption shares of three energy groups |
| `results-cell.txt` | 20 % cell, 36 million active histories |
| `results-core-box-fuels.txt` | core, bare box, cubes, 45 % and 93 % fuel, water density × 0.9, fuel at 600 K |
| `results-water-thickness.txt` | k∞ against the half-thickness `wc` of the water channel (benchmark 0.1115 cm), 20 % and 93 % fuel; thickness × 2 and × 4 |
| `results-loading-water2.txt` | k∞ against uranium loading (`m` = 1 is 390 g of U-235 per element) and four more channel widths |
| `results-cell-bound-free.txt` | 20 % cell with hydrogen bound in water (`sab=1`, the default) and with free hydrogen (`sab=0`), two seeds each, 36 million active histories per run. Seed 160: physicist's review of Chapter 16, 28 threads; seed 161: writer of Chapter 16, 16 threads. The option `bin=` (folder of the data files) is left out of the first lines |
| `results-cell-unresolved.txt` | 20 % cell with other group bounds: `ec1`/`ec2` 20 to 149 keV (unresolved range of U-238) and 2.25 to 25 keV (of U-235) |
| `thermal_spectrum_test.py` | small spectrum calculation below 0.625 eV with a free proton gas; argument: the folder of binary files |
| `uranium_below_0p7eV.csv` | U-235 and U-238 capture and fission, 294 K, log-log interpolation within 0.4 % |

Data: ENDF/B-VIII.0 at 294 K (H-1, O-16, Al-27, C-12, U-235, U-238); hydrogen bound in water from ENDF/B-VII.1. The library files
(about 300 MB) are not kept here.

Options are written as `name=value`: `n` histories per generation, `skip` and `act` passive and active generations, `seed`, `ec1` and `ec2`
the two group bounds in eV, `threads` the number of processors (0: all but two). The random streams depend on `threads`, so a run is
repeated exactly only with the same seed **and** the same number of threads.

In the tallies g1 is above 5.53 keV, g2 from 0.625 eV to 5.53 keV, g3 below 0.625 eV; each value is per neutron produced.

**What it can be trusted for.** k∞ agrees with ANL's printed values within 0.3 % for all three fuels (TECDOC-233). The core model is
1.1 % above ANL's core: use it for differences only. There is no comparison with a measurement.
