# Power and temperature of the hottest plate: calculations for Chapter 19 (2026-12-11)

Written by the physicist reviewer of Chapter 19. Core: IAEA 10 MW benchmark, 20 % fuel, start of cycle (5/25/45 %), equilibrium xenon
1.884e-8 per barn and centimetre, trap full of water (and, for Chapter 15, the aluminium block with a square water hole of 50 mm).

| File | What it does |
|---|---|
| `Program.cs`, `mc.csproj` | the Monte Carlo of `research/ch15-montecarlo` with **real plates**: meat 6.3 cm wide, 0.7 cm on each side without fuel (side plates, margins and water mixed), power by height, blades half in (`half=1`) |
| `runs.sh`, `out/` | six runs: `w-out`, `w-half`, `al-out`, two seeds each. `.mesh`: neutron production by plate and 0.35 cm strip, four quadrants folded; `.ax`: by height; `.log`: k and rates |
| `py/power.py` | `results/peaks.txt`, `results/axial.txt`, `results/strip-above-trap.txt`; the mean maps `results/map-*-rods-out.txt` in the format that `companion/ch15/montecarlo.py` reads |
| `py/edge.py` | two-dimensional conduction at the plate edge, `results/edge.txt` |
| `py/photons.py` | who absorbs the gammas, `results/photons.txt` |
| `py/flux_route.py` | the parts of the 15 per cent, `results/flux-route.txt`; reads the runs of `research/ch17-montecarlo` |

Monte Carlo: continuous energy, ENDF/B-VIII.0 at 294 K, thermal scattering in water, 20 million active histories for each run (200,000 x 100
cycles, 20 skipped). k = 1.0495 (water, rods out), 0.9989 (water, half in), 1.0565 (aluminium, rods out), each ± 0.0004.

## Results

F = power of a strip of **real meat** over the core mean (551 plates x 6.3 cm). Statistical error of a single strip 0.6 % for each run, of the
averages below 0.005. Systematic error about 3 %: a track counts for the strip of its middle (neighbouring strips go up and down by 3 %), and the fuel model below.

| Place | water, rods out | water, half in | aluminium, rods out |
|:--|--:|--:|--:|
| above the trap: outermost 3.5 mm of the meat, 8 central plates | 2.14 | 2.27 | 1.61 |
| the same plates, mean over the width | 1.19 | 1.26 | 1.11 |
| beside the trap: first whole plate, middle of the width | 2.07 | 2.17 | 1.60 |
| the same plate, mean over the width | **2.00** | 2.10 | 1.55 |
| second whole plate, mean over the width | 1.73 | 1.80 | 1.42 |
| channel between these two plates (for the water) | **1.87** | 1.95 | 1.49 |
| plate cut by the boundary of the trap, x 2 (see below) | 2.50 | 2.62 | 1.76 |
| axial peak: core / 8 central plates above the trap | 1.272 / 1.280 | 1.453 / 1.384 | 1.264 / 1.264 |
| share of the upper half: core / the same plates | 0.50 / 0.50 | 0.366 / 0.395 | 0.50 / 0.50 |

- **Blades half in**: axial peak x 1.14 (core), x 1.08 to 1.09 (plates above the trap); power of the hot plates x 1.05 to 1.06. Product about 1.15.
- **Wall temperature** (`axial.txt`): F = 1.876: 80.5 to 81.0 → 84.8 to 86.1 °C from the shape alone, about 88 with the x 1.06. F = 2.10: 85.6 to 86.1 → 90.4 to 91.8.
- **Edge** (`edge.txt`): uniform power, centre of the meat at the edge cooler than the one-dimensional value by 6.2 K at the mean flux, 15.6 K at 2.52 times;
  below 1 K from 6 mm on. Plates above the trap: F = 2.34 at the edge, but the largest wall flux is 1.77 times the mean, 3.8 mm inside.
- **Plates keep 0.92** of the 199.08 MeV for one fission (0.946 of 194.08; 0.912 of 201.3); 2.3 MeV of gammas stop in the water between the plates, 4.4 outside the fuel.
- **The 15 per cent** (route through nuclei, cross section and flux over the power): published flux 1.076, flux in the meat against the cell 1.071, cross
  section 1.068, place of the burned fuel 1.024, plutonium 0.908, conversion to 2200 m/s and thermal share 1.005 x 1.004.
  **The product is 1.154 by construction.** The factors are the steps between two calculations of one quantity; that they close proves nothing.

## What is approximate

- **Fuel:** burned fuel is less U-235, plutonium counted as U-235, a 1/v absorber for the other products. So the line "plutonium 0.908" is an input
  as much as a result (± 0.02). Burnup uniform inside an element. Control elements: guide plates explicit, side plates mixed.
- **Half element beside the trap:** the benchmark cuts an element in the middle; one plate lies on the cut and has half its meat. No real core has such a
  plate. Its x 2 value shows how fast the power rises towards the water: a first plate 3.5 mm nearer would have 2.5 instead of 2.0.
- **Trap and reflector:** no thermal scattering data for graphite; mixture of water and aluminium above and below the fuel.
- `axial.txt`: height shapes were kept for the element above the trap, not for the half element.
- `edge.txt`: h the same along the whole face and no heat into the side plates; the curve at the edge is an extrapolation of 3.5 mm strips.
- `photons.txt`: a rough estimate. Core homogenised in water, no graphite, no trap, electrons stop where they are made, spectra as simple exponentials; 0.91 to 0.93.
- No comparison with a measurement. Use for ratios, not for k.

## Difference from `research/ch15-montecarlo`

That run mixes the side plates into the cells, so fuel fills 7.7 cm of the width, but its program takes the core mean with 6.3 cm. The printed 2.4 and 1.7 are
therefore on no consistent basis. On its own basis (7.7 cm) that run has 2.98 in the first 3.5 mm above the trap, where the real core has no meat.

## To repeat

Data files as in `research/ch14-montecarlo/README.md` (folder `bin`), and the Ag-In-Cd file from `research/ch15-montecarlo/blade.py`. Work in a copy
outside the project. Python needs numpy and scipy.

```
dotnet build mc.csproj -c Release -o run
sh runs.sh
python py/power.py
python py/edge.py
python py/photons.py > results/photons.txt
python py/flux_route.py ../ch17-montecarlo > results/flux-route.txt
```

The random numbers depend on `threads`: keep the number to get the same digits.
