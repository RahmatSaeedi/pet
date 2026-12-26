# Checks of Chapter 13 by a second method (2026-12-11)

Written by the physicist reviewer of Chapter 13 (Monte Carlo) and by the writer (eta of U-235). `companion/ch13/l_secondway.py`
reads the printed k values from here; it does not run the Monte Carlo again.

| File | What it holds |
|---|---|
| `Program.cs`, `mc.csproj` | continuous-energy Monte Carlo (C#, .NET 10): the program of `research/ch09-montecarlo/` with one more option, `ht` = density factor of the water in the flux trap |
| `results-core.txt` | three runs of the full core with fresh 20 % fuel, 60 million active histories each: reference; U-238 at 600 K (`u8=U238_600`); trap water at 90 % density (`ht=0.9`) |
| `eta_maxwell.py`, `results-eta.txt` | eta of U-235 averaged over a pure Maxwell spectrum, 20 to 100 °C |

The two cell runs that go with the Doppler comparison are in `research/ch09-montecarlo/` (`results-cell.txt`, and the line
`geo=cell u8=U238_600` of `results-core-box-fuels.txt`).

**Data.** ENDF/B-VIII.0 at 294 K (H-1, O-16, Al-27, C-12, U-235, U-238) and U-238 at 600 K; hydrogen bound in water from
ENDF/B-VII.1. The library files are not kept here; `getendf.py` and `export.py` in `research/ch09-montecarlo/` make the binary files.

**How to run.** `dotnet run -c Release -- bin=<folder of binary files> geo=core n=1000000 act=60 skip=25 v=1 ht=0.9 seed=3`
(about six minutes on this computer). `python eta_maxwell.py U235.h5` needs `h5py`.

**What is left out.** The fuel is fresh: no burnup, no xenon, no samarium, no plutonium. The flux trap holds water only. Only the
temperature of U-238 is changed, not its thermal expansion and not U-235. The trap water was changed by ten per cent only. The core
model lies 1.1 % above the published k of ANL: use it for differences, not for k. There is no comparison with a measurement.

Results used in the book: cell −2.95 ± 0.08 and core −2.37 ± 0.09 (10⁻⁵ per K, 294 to 600 K), ratio 1.25 ± 0.06; trap water
+247 ± 21 pcm; eta of U-235 constant within 0.02 % between 20 and 100 °C in a Maxwell spectrum.
