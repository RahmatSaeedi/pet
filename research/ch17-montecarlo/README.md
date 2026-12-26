# Thermal flux in the trap of the benchmark core: Monte Carlo (Chapter 17, 2026-12-11)

Question: the three published calculations of this core all use diffusion theory. How far is the **absolute** thermal flux in the trap from
a calculation with another method? Core: IAEA 10 MW benchmark, 20 % fuel, start of cycle (5/25/45 %), water in the trap, control
elements out. Written by the physicist reviewer of Chapter 17; `sum.py` and the runs were evaluated again by the coordinator.

| File | What it holds |
|---|---|
| `Program.cs`, `mc.csproj` | the Monte Carlo of `research/ch14-montecarlo`, with tallies of flux and 1/v rate in the trap and in four fuel classes (`trapout=`) |
| `runs.sh`, `out/` | six runs (16 to 20 million active histories each) and their tallies, per source neutron |
| `py/ana.py`, `py/fit.py`, `py/sum.py` | fluxes at 10 MW (3.1e10 fissions per joule); `fit.py` extrapolates the flux to the axis; `sum.py` writes `results-table.txt` |
| `py/fold.py` | capture rate of Lu-176 in the calculated spectrum (needs the ENDF/B-VIII.0 file of Lu-176) |

## Results (below 0.625 eV, mean over 60 cm height, 10 MW; statistical error, one standard deviation, from four runs)

| | Monte Carlo | published | factor |
|:--|--:|:--|--:|
| centre of the trap (axis) | (2.480 ± 0.007)e14 | ANL 2.585, EIR 2.492, CNEA 2.367; mean 2.481 | 1.000 |
| mean over the trap, 8.1 × 7.7 cm | (1.790 ± 0.002)e14 | ANL 1.902, CNEA 1.722; mean 1.812 (EIR 2.025, other region) | 0.988 |
| mean over the fuel, 93,555 cm³ | 4.007e13 | ANL 4.47, EIR 4.03, CNEA 4.15 | 0.95 |
| centre / fuel | 6.19 ± 0.02 | 5.78, 6.19, 5.70; mean 5.89 | 1.05 |

The 2 × 2 cm square around the axis has 2.44e14, 1.36 times the trap mean.
Book value of the factor: **1.00 ± 0.03**: composition of the burned fuel 1.8 % (run `poison`: more 1/v absorber, k 1.053 → 1.025, trap flux +1.7 %),
energy per fission 0.9 %, statistics 0.3 %, rounded up for what was not tested (burnup map in three steps, control elements out, one library).

## Shared with the published calculations, and not shared

- **Shared:** geometry and loading of the benchmark, power, and nearly the same energy per fission.
- **Not shared:** cross sections (ENDF/B-VIII.0, no group constants), transport against diffusion, explicit plates.
- Burned fuel is simple: less U-235, plutonium counted as U-235, a 1/v absorber for the other products. No comparison with a measurement.

## To repeat

Data files as in `research/ch14-montecarlo/README.md` (folder `bin`). Work in a copy outside the project.

```
dotnet build mc.csproj -c Release -o run
sh runs.sh
python py/sum.py out/base1.txt out/base2.txt out/base11.txt out/base12.txt out/poison.txt out/fresh.txt
```

The random numbers depend on `threads`: keep the number to get the same digits.
