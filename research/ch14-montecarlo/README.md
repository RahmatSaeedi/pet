# Xenon by position in the benchmark core: Monte Carlo check (Chapter 14, 2026-12-11)

Question: after a shutdown, is an atom of the **added** xenon worth more than an atom of equilibrium xenon? The
two-group diffusion model said about 18 % more. This folder tests it with a transport calculation.
Core: IAEA 10 MW benchmark, 20 % fuel, start of cycle (5/25/45 %), trap in the centre. Written by the physicist reviewer.

| File | What it holds |
|---|---|
| `Program.cs`, `mc.csproj` | the Monte Carlo of `research/ch09-montecarlo`, with burned fuel, xenon, and (`geo=xcore`) one xenon density for each half element (4.05 × 3.85 cm) and each of five 6 cm layers of the half height: 125 blocks in one eighth of the core |
| `make_xe.py` | writes the data files of Xe-135 (one resonance, fitted to 2.65 million barns at 0.0253 eV and the Westcott factors) and of a 1/v absorber |
| `xenon3d.py`, `dist.py` | two-group diffusion model in three dimensions; `dist.py` makes the files `xe-*.txt` |
| `xe-eq`, `xe-peak`, `xe-peak-even` (`.txt`) | densities used: equilibrium; 8.4 h after shutdown; the atoms of the second spread evenly. `xe-sat*` (14 h) is there but was **not** run |
| `dist.txt`, `diffusion-blocks.txt` | worths and block values of the diffusion model |
| `runs.sh`, `results-position.txt`, `an.py`, `position.txt` | the 16 runs, their output, the analysis and its result |
| `owndist.py`, `mc-blocks.txt`, `owndist.txt` | the same test with the power and flux that the Monte Carlo found itself |
| `results-uniform.txt`, `uniform.py`, `uniform.txt` | three earlier runs with evenly spread xenon |

## Results (24 million active histories for each seed, four seeds for each state)

| | Monte Carlo | diffusion, same blocks |
|:--|--:|--:|
| equilibrium xenon | 3170 ± 19 pcm | 3188 |
| added at 8.4 h, by position | **3348 ± 21** pcm | 3373 |
| added, the same atoms evenly | 2844 ± 25 pcm | 2861 |
| by position minus evenly | **504 ± 25** pcm | 512 |
| added by position / added evenly | **1.177 ± 0.010** | 1.179 |
| worth per added atom / per equilibrium atom | **1.164 ± 0.013** | 1.167 |
| the same, atoms evenly | 0.989 ± 0.013 | 0.988 |

Blocks flatten the distribution inside an element. In the diffusion model the full distribution gives 3413 pcm and 1.178, one
per cent more than the blocks. So the best value is **1.17 to 1.18**.

Earlier runs, evenly spread xenon (1.88×10⁻⁸ per barn-cm of meat): worth 3224 ± 54 pcm, worth / share 1.56 ± 0.03; the 16 runs give
1.55 ± 0.01. Thermal absorptions (below 0.625 eV) for 150 fission neutrons: 78 in the meat, 87 in the whole fuel cells.

## What is shared with the diffusion model, and what is not

- **Shared:** the xenon distributions, and what made them: iodine proportional to the local power, yields, decay constants, mean
  thermal flux 4.47×10¹³, burnup uniform inside an element. `owndist.py` tests the first item: with the power and flux of the
  Monte Carlo the ratio is 1.178 instead of 1.167 (weighed by the diffusion model), although single blocks differ by up to 22 % in power.
- **Not shared:** cross sections (ENDF/B-VIII.0 and the fitted xenon resonance against EIR group constants), transport against
  diffusion, and the geometry (plates against homogenised elements).
- Densities are scaled to 10 MW (2.00×10²⁰ equilibrium atoms); the EIR constants with ANL's mean flux would give 10.9 MW.
- Burned fuel is represented simply: less U-235, with the plutonium counted as U-235, and a 1/v absorber for the other products.
  $k$ is 1.053 where ANL has 1.021. Use the folder for differences and ratios only. No comparison with a measurement.

## To repeat

Data files first: `getendf.py` and `export.py` in `research/ch09-montecarlo` (they need the library, about 300 MB), into a folder `bin`
here; then `python make_xe.py` adds `bin/Xe135.bin` and `bin/V1.bin`. Work in a copy of this folder outside the project. Python needs numpy and scipy.

```
dotnet build mc.csproj -c Release -o run
python dist.py 2                                        # densities, 2 minutes
sh runs.sh bin > results-position.txt   # 75 minutes on 16 threads
python an.py results-position.txt out > position.txt    # also writes out/mc-blocks.txt (region files in out/ are not kept here)
python owndist.py 2 mc-blocks.txt
run/mc.exe bin=bin geo=core burn=1 n=300000 skip=12 act=45 v=1 seed=1 threads=30
run/mc.exe bin=bin geo=core burn=1 n=300000 skip=12 act=45 v=1 x1=1.88e-8 x2=1.88e-8 x3=1.88e-8 seed=2 threads=30
run/mc.exe bin=bin geo=core burn=1 n=300000 skip=12 act=45 v=1 x1=3.585e-8 x2=3.585e-8 x3=3.585e-8 seed=3 threads=30
python uniform.py                                       # reads results-uniform.txt
```

The random numbers depend on `threads`: keep the number to get the same digits.
