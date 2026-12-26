# Transport calculation of the benchmark core with control rods (Chapter 15, 2026-12-11)

Program and runs by the physicist reviewer of Chapter 15; the program is that of `research/ch14-montecarlo` / `ch11-montecarlo` with
explicit absorber blades and two kinds of flux trap added. The chapter reads `results-k.txt` through its register; nothing is typed by hand.

| File | What it holds |
|---|---|
| `Program.cs`, `mc.csproj` | continuous-energy Monte Carlo (C#, .NET 10), plates and blades explicit, side plates smeared |
| `blade.py`, `getendf.py`, `mknuc.py`, `core2d.py` | read the cross-section libraries and write the small binary files of the program (`blade.py`: Ag-In-Cd) |
| `run_k.sh` | commands of the seven runs, with the seed |
| `results-k.txt` | k of the seven runs (one run each, 20 million histories) |
| `results-map-water-rods-out.txt`, `results-map-aluminium-rods-out.txt` | reaction rates by position, rods out, for the two traps |

State: start of cycle, burnup map of TECDOC-233 p. 445, equilibrium xenon 1.884e-8 per barn and centimetre uniform in the fuel, 294/600 K data.
`trap=w` is the trap full of water (TECDOC-233), `trap=al` the aluminium block with a square water hole of 50 mm (TECDOC-643).
`rods=` lists the control elements with the blades fully in (0 to 3; empty = all out).

| run | k |
|---|---|
| water trap, rods out / four in / one in / three in / pair 0,1 in | 1.05293 / 0.92980 / 1.02739 / 0.96841 / 0.99933 |
| aluminium trap, rods out / four in | 1.05879 / 0.93176 |

Statistical standard deviation 0.0003 to 0.00035 each. Derived: the change of the trap alone +526 ± 44 pcm; four rods 0.1258 (water), 0.1288
(aluminium); one rod 0.0236; three rods 0.0829.

**What it can be trusted for.** Ratios and differences of states of one core: the share of the bank lost with one missing rod (34 %), a
missing rod in units of its own single worth (1.82), the direction and rough size of the effect of the trap.
**Not for:** the value of k itself. The burned fuel is an approximate mixture (plutonium and fission products as equivalents), so k may be
wrong by some hundred pcm or more. The bank is 11 to 13 % below ANL's 0.1447, and the cause has not been isolated. One seed per run. There is
no comparison with a measurement.
