# Transport calculation of the benchmark core with fresh fuel (Chapter 11, 2026-12-11)

Program and runs `-a` by the physicist reviewer of Chapter 11; runs `-b` and the two site runs repeated by the chapter's writer with
other random seeds and more histories. `companion/ch11/l_transport.py` reads the `results-*` files and prints the means that the
chapter quotes (`companion/ch11/expected/l_transport.txt`); nothing is typed from here by hand.

| File | What it holds |
|---|---|
| `Program.cs`, `mci.csproj` | continuous-energy Monte Carlo (C#, .NET 10): the core of Chapter 9's program with the map of TECDOC-233 p. 445, plus the importance-weighted worth of a small object |
| `getendf.py`, `export.py`, `mknuc.py` | read the cross-section libraries and write the small binary files that the program reads (`mknuc.py`: tellurium and lutetium) |
| `imp.py`, `core2d.py` | importance table of a two-group core calculation, used only as a weight |
| `run_worth.sh`, `run_sites.sh` | commands of the runs `-b` and of the site runs, with seeds |
| `results-worth-P1/P4/P3-a/b.txt` | worth of eight objects at the trap centre, in the water beside the core and in the graphite |
| `results-trap-water-a/b.txt` | all the water of the trap at 90 % density (run `-a` also 50 %, empty, aluminium) |
| `results-sites-a/b.txt` | k, flux and importance at the three sites, reaction rates by material and energy group |

**How a worth is found.** The neutrons that enter a small box around the object are stored. They are then followed again with each object
in the box; every fission neutron counts with the importance of its place. The difference of the two scores is the worth. No difference
of two values of k is taken, so a few million histories resolve a few tenths of a pcm. An object is a cube: 3.5 cm3 inside 8 cm3 inside
10 cm3 (`vars=a,b,c` are the materials of the three layers; w water, g graphite, v empty, al aluminium, te TeO2, lu Lu2O3).

Data: ENDF/B-VIII.0 at 294 K; hydrogen bound in water from ENDF/B-VII.1. Tellurium: resonances of Te-122, Te-123 and Te-125 from the
ENDF/B-VIII.0 resonance parameters, the other isotopes as 1/v absorbers with their thermal cross sections. Lutetium: resonances of
Lu-175 and Lu-176 from the same library. Carbon atoms are treated as a free gas, not bound in graphite. The library files are not kept
here.

In the tallies g1 is above 5.53 keV, g2 from 0.625 eV to 5.53 keV, g3 below 0.625 eV; each value is per neutron produced.

**What it can be trusted for.** The fuel is fresh and no rod is in the core, so compare it with the two-group model with fresh fuel
(`l_transport.py` does that in its part d), or take signs and rough sizes. k is about 1.1 % above ANL's fresh core. The importance used as weight is that of a two-group calculation.
The errors printed are statistical only. There is no comparison with a measurement.
