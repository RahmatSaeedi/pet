# Chapter 16 research notes — computational methods, nuclear data, V&V

Compiled 2026-11-21 (access date of every source below unless stated). Bib
keys are in `refs/ch16.bib` (new) or the files named. Numbers are copied as
printed; every table number was read on the rendered page image, not on the
text layer (the TECDOC-233 scan scrambles columns; the ENDF/B-VIII.0 text
layer misaligns table columns too).

Page convention: "p. 66 (PDF 75)" = printed page number, then the 1-based page
index of the downloaded PDF.

## 1. TECDOC-233 participants

Source: IAEA-TECDOC-233 (1980), *Research Reactor Core Conversion from the Use
of Highly Enriched Uranium to the Use of Low Enriched Uranium Fuels:
Guidebook*, key `iaea_tecdoc233` (references.bib). URL
https://www-pub.iaea.org/MTCD/Publications/PDF/te_233_web.pdf (29,592,510
bytes, 711 PDF pages), accessed 2026-11-21. Printed-to-PDF offset: +9 in the
main text, +4 in App. F-1 … F-5, +1 in F-6 (pages 563–564 are missing from the
scan), 0 in F-7.

### 1.1 Main-text summary (Section 2.4 "Benchmark" Calculations, pp. 60–70)

- p. 60 (PDF 69), §2.4.1: "benchmark problems were calculated by seven
  international centers"; emphasis on comparison of results, not absolute
  values; configurations "idealized and simplified"; conclusions about actual
  reactor performance "should not be drawn from them".
- Same page: burnup states were specified in % loss of U-235 atoms; some groups
  applied the % only to the 93 % case and used the same MWd for the others
  ("MWD" rows), others used the % in all cases ("%" rows). Both are in the
  summary tables.
- p. 60, §2.4.2: k∞ curves (Figs. 2-26…2-28, pp. 63–65, PDF 72–74) show "good
  agreement within the majority"; deviations for JAERI (reason in App. F-6
  §1.3) and small ones for EIR. keff deviations "below 1 % Δρ from each other
  (with only one exception)" (Table 2-17); INTERATOM chosen arbitrarily as the
  basis.
- p. 61 (PDF 70), Table 2-15 specifications: active height 600 mm;
  extrapolation length 80 mm; "X-Y Calculations only"; 23 plates per standard
  element, 17 per control element; HEU 93 %, 280 g U-235/element, 21 w/o U in
  UAlx-Al; MEU 45 %, 320 g, 40 w/o; LEU 20 %, 390 g, 72 w/o; 10 MWth;
  3.1×10¹⁰ fission/J; water and fuel 20 °C; 1.7 bar; homogeneous Xe at
  average power density; three edit groups: thermal 0–0.625 eV, epithermal
  0.625 eV–5.531 keV, fast > 5.531 keV.

#### Table 2-16 "Reactivity level (k_eff)", p. 66 (PDF 75)

Columns as printed: GERMANY (INTERATOM), USA (ANL), SWITZERL. (EIR), AUSTRIA
(OSGAE), FRANCE (CEA), ARGENTINA (CNEA), JAPAN (JAERI). Blank = not given.

| Enr. | Core | INTERATOM | ANL | EIR | OSGAE | CEA | CNEA | JAERI |
|---|---|---|---|---|---|---|---|---|
| 93 | BOL | 1.0328 | 1.0233 | 1.0368 | 1.0320 | 1.0404 | 1.0377 | 1.0420 |
| 93 | EOL | 1.0101 | 1.0004 | 1.0138 | 1.0090 | 1.0170 | 1.0143 | 1.0220 |
| 93 | FRESH | 1.1888 | 1.1834 | 1.1939 | 1.1966 | 1.202 | 1.2002 | 1.1810 |
| 45 | BOL (MWD) | 1.0474 | 1.0410 | | | | | |
| 45 | EOL (MWD) | 1.0309 | 1.0238 | | | | | |
| 45 | BOL (%) | 1.0311 | 1.0247 | 1.0306 | 1.0334 | 1.0408 | | 1.0489 |
| 45 | EOL (%) | 1.0108 | 1.0033 | 1.0099 | 1.0116 | 1.0190 | | 1.0306 |
| 45 | FRESH | 1.1790 | 1.1782 | 1.1791 | 1.1896 | 1.195 | | 1.1811 |
| 20 | BOL (MWD) | 1.0599 | 1.0540 | | | | | |
| 20 | EOL (MWD) | 1.0485 | 1.0419 | | | | | |
| 20 | BOL (%) | 1.0278 | 1.0213 | 1.0178 | 1.0320 | 1.0394 | 1.0332 | 1.0578 |
| 20 | EOL (%) | 1.0091 | 1.0014 | 1.0000 | 1.0120 | 1.0191 | 1.0130 | 1.0412 |
| 20 | FRESH | 1.1683 | 1.1683 | 1.1594 | 1.1813 | 1.187 | 1.1815 | 1.1834 |

Reading notes: EIR 93 BOL is smudged on the scan ("1.03_8"); read 1.0368,
confirmed by EIR's own Table 7 (1.036826, App. F-3) and by Table 2-17's
+.37 %. ANL 93 EOL reads "1.0004" (ANL Table 10: 1.00038).

#### Table 2-17 "Comparison of reactivity level", p. 66 (PDF 75)

Deviation Δρ of each lab from INTERATOM, as printed (LEU and HEU rows):

| Enr. | State | INTERATOM k | ANL | EIR | OSGAE | CEA | CNEA | JAERI |
|---|---|---|---|---|---|---|---|---|
| 93 | BOL | 1.0328 | −.90 % | +.37 % | −0.08 % | +.71 % | −0.45 % | +0.85 % |
| 93 | EOL | 1.0101 | −.96 % | +.36 % | −0.11 % | +.68 % | −0.41 % | +1.15 % |
| 93 | FRESH | 1.1888 | −.38 % | +.36 % | +0.55 % | +.92 % | −0.41 % | −0.55 % |
| 20 | BOL (%) | 1.0278 | −.63 % | −.96 % | +0.40 % | +1.08 % | −0.5 % | +2.75 % |
| 20 | EOL (%) | 1.0091 | −.76 % | −.90 % | +0.28 % | +0.98 % | −0.38 % | +3.06 % |
| 20 | FRESH | 1.1683 | .00 % | −.66 % | +0.94 % | +1.35 % | −0.96 % | +1.09 % |

Check by program (Δρ = 1/k_INTERATOM − 1/k_lab from Table 2-16): every column
reproduces within ±0.01 % EXCEPT CNEA, whose printed signs are inverted (CNEA
k > INTERATOM k in every row, so Δρ must be positive: computed +0.46/+0.41/
+0.80 % for 93 % and +0.51/+0.38/+0.96 % for 20 %); CNEA 93 FRESH is printed
−0.41 % but Table 2-16 gives +0.80 %. Treat the CNEA column of Table 2-17 as a
misprint; use Table 2-16.

#### Table 2-18 "ANL-results, comparison of Monte Carlo and diffusion theory eigenvalues", p. 67 (PDF 76)

| Core | Monte Carlo k_MC ± σ | Diffusion k_D | k_MC − k_D | (k_MC − k_D)/σ |
|---|---|---|---|---|
| 93 % FRESH | 1.189 ± .0033 | 1.18343 | +.006 | 1.82 |
| 20 % FRESH | 1.168 ± .0033 | 1.16830 | .0 | 0. |
| 93 % EOL** | 1.045 ± .0036 | 1.03366 | +.011 | 3.06 |
| 20 % EOL** | 1.048 ± .0034 | 1.03934 | +.009 | 2.65 |
| 20 % EQ MWD** | 1.072 ± .0027 | 1.06847 | +.004 | 1.48 |

Footnotes: "* 100,000 histories per calculation"; "** these calculations did
not include lumped fission products". (App. F-1 p. F-1.5, printed 451, PDF
455: VIM, 3-D, continuous energy; 15.0 cm Al–H2O axial reflector (20/80 vol.)
then 15.0 cm water; 222 bodies, 886 material regions fresh / 1326 EOL;
"statistical uncertainity … about 1/3 %".)

#### Table 2-19 "Comparison of reactivity-loss (Δρ) by burnup", p. 67 (PDF 76)

| Enr. | Equal burnup in | ANL | INTERATOM | OSGAE | EIR | CEA | JAERI | CNEA |
|---|---|---|---|---|---|---|---|---|
| 93 w/o | MWD / % | 2.24 % | 2.18 % | 2.21 % | 2.19 % | 2.21 % | 1.88 % | 2.22 % |
| 45 w/o | MWD | 1.61 % | 1.53 % | | | | | |
| 45 w/o | % | 2.08 % | 1.92 % | 2.09 % | 1.99 % | 2.06 % | 1.70 % | |
| 20 w/o | MWD | 1.10 % | 1.03 % | | | | | |
| 20 w/o | % | 1.94 % | 1.81 % | 1.92 % | 1.75 % | 1.91 % | 1.51 % | 1.93 % |

Check: 1/k_EOL − 1/k_BOL from Table 2-16 reproduces every entry within
0.01 % (e.g. ANL 20 %: 1.95 from the 4-digit table, 1.94 from ANL's 5-digit
Table 10). The BOL→EOL step is one 5 % burnup step (Fig. 2-25, p. 62, PDF 71);
OSGAE Table 4 gives the core-average burnups: BOL ("equilibrium core") 24.2 %,
EOL ("burn up core") 29.2 %, and 268/307/374 MWd per 5 % step for
HEU/MEU/LEU (p. F-4.07, printed 537, PDF 540).

Other main-text tables (not transcribed): Table 2-20 (Δρ by enrichment
reduction, p. 69, PDF 78), Table 2-21 (Pu-239 g per element at 50 % burnup,
p. 69). Conclusion p. 69: comparisons "indicate that the calculations … are in
good agreement with each other".

### 1.2 Each participant (App. F, printed pp. 443–628)

| Lab (App.) | Cell/lattice code and data | Groups | Core model | Own keff table |
|---|---|---|---|---|
| ANL, USA (F-1, p. 447ff) | EPRI-CELL (GAM-I non-thermal, THERMOS thermal, CINDER burnup), ENDF/B-IV added for important isotopes; U-238 shielding factors from MC²-2 with ENDF/B-IV (k of the 20 % case +0.004 with them) — p. F-1.2 (448, PDF 452) | 5 groups (10 MeV/0.821 MeV/5.53 keV/1.855 eV/0.625 eV/0), Table 1 p. F-1.7 (453, PDF 457); edits in 3 | DIF2D x-y diffusion, quarter core, 51×56 mesh, axial 30 cm half-height + 8 cm savings (p. F-1.4, 450, PDF 454); plus VIM 3-D continuous-energy Monte Carlo (ref. 7, Prael & Milton FRA-TM-84, 1976) | Table 10 p. F-1.16 (462, PDF 466); MC Table 15 p. F-1.22 (468, PDF 472) |
| INTERATOM, FRG (F-2, p. 469ff) | "same computer codes and cross section libraries" as App. C (p. F-2.2, 470, PDF 474): MONSTRA burnup code = MUFT-type 20 groups (0.625 eV–10 MeV) + SN thermal 25 groups, INGAMM3 resonance (p. C-68, 354, PDF 362). Library of MONSTRA not named; independent check chain INGAMM3-HOBBI-IANSN "based on ENDFB IV" (p. C-69, 355, PDF 363) | IAMADY up to 4 groups (number used for the benchmark not stated) | IAMADY 2-D (RZ/XY) diffusion | Only figures (F.2.1 keff vs burnup, F.2.2 k∞), p. F-2.3 (471, PDF 475); numbers in Table 2-16 |
| EIR, Switzerland (F-3, TM-SR-119/Rev.1, p. 485ff) | WIMS-D1, 69-group library, "spectrum version 2", slab cell (p. F-3.3, 487, PDF 491) | 5 groups (also 2), Table 1 p. F-3.4 (488, PDF 492); "at least 4 neutron energy groups must be used" (SAPHIR experience) | CODIFF (BOXER system) x-y diffusion, 5 groups, 42×46 mesh, B_z² 1.7087e-3 cm⁻² (8 cm savings) (p. F-3.12, 496, PDF 500) | Table 7 p. F-3.12 (496, PDF 500), two flux levels |
| OSGAE, Austria (F-4, p. 531ff) | WIMS-D with its 69-group library (Taubmann, AEEW-M 1234, 1975); 33 explicit FP + 1 lumped; cell transport in 22 groups (p. F-4.02–4.04, 532–534, PDF 535–537) | 5 diffusion groups | EXTERMINATOR-2 (ORNL-4078) 2-D diffusion, quarter core, 2400 mesh points, CYBER 74 | Table 4 p. F-4.07 (537, PDF 540) |
| CEA, France (F-5, p. 553ff) | APOLLO (collision probabilities, 1-D), library 99 groups (52 fast + 47 thermal) containing UKNDL and ENDF/B-IV isotopes, Cook FP added (p. F-5.4, 556, PDF 559) | 4 groups (10 MeV/0.9 MeV/5.50 keV/0.625 eV/0) | NEPTUNE system, BILAN module: 2-D finite-element diffusion, axial buckling with 80 mm extrapolation, local Xe (p. F-5.5–5.6, 557–558, PDF 560–561) | Table 2 p. F-5.6 (558, PDF 561) |
| JAERI, Japan (F-6, p. 583ff) | MGCL 137-group library from ENDF/B-IV (RESEND-D, SUPERTOG, FLANGE/PIXSE), cell by ANISN (App. E-2 p. E-2.3–2.4, 413–414, PDF 419–420); for the benchmark the cut-off energies were changed to ANL's (p. F-6.2, 584, PDF 585) | 3 groups (16.487 MeV/5.5308 keV/0.68256 eV/3.3e-5 eV), Table F.6.1 p. F-6.4 (586, PDF 587) | ADC x-y diffusion (benchmark); DIFFUSION-ACE-2 3-D for the separate loading study | Table F.6.5 p. F-6.12 (594, PDF 595) |
| CNEA, Argentina (F-7, p. 609ff) | WIMS-D with its 69-group library, pin-cell option, S4; reflector constants from the 200-group GGTC-ENEL library (p. F-7.02, 610, PDF 610) | 5 cell groups; core in 3 groups | EXTERMINATOR-II x-y, quarter core, 48×52 mesh, B_z² 1.709e-3 (8 cm savings) (p. F-7.03, 611) | Table V (pitch conservation) p. F-7.09 (617); Table V′ (meat-thickness conservation) p. F-7.10 (618) |

Own-table keff values (more digits than Table 2-16):

- ANL Table 10 (p. F-1.16, 462, PDF 466), x-y diffusion: 93 % fresh 1.18343,
  BOL 1.02333, EOL 1.00038, EOL no lumped FP 1.03366; 45 % fresh 1.17817, BOL
  (% burnup) 1.02471, EOL (%) 1.00331, BOL (equal MWd) 1.04095, EOL (equal MWd)
  1.02381; 20 % fresh 1.16830, BOL (%) 1.02127, EOL (%) 1.00142, BOL (equal
  MWd) 1.05399, EOL (equal MWd) 1.04187, EOL (%) no lumped FP 1.03934, EOL
  (equal MWd) no lumped FP 1.06847.
- EIR Table 7 (p. F-3.12): columns φ 4.1e13 | φ 8.1–8.9e13. 93 %: fresh
  1.1939413 (one value); BOL 1.036826 | 1.032204; EOL 1.013799 | 1.009607;
  "mean bu 30 %" – | 1.033061. 45 %: fresh 1.179125; BOL 1.030593 | 1.026669;
  EOL 1.009911 | 1.006831; mean 30 % – | 1.026824. 20 %: fresh 1.15937; BOL
  1.017854 | 1.010724; EOL 0.999954 | 0.992637; mean 30 % – | 1.009695.
  Operation time MWd: ~1300/268 (93), ~1460/298 (45), ~1800/369 (20).
- OSGAE Table 4 (p. F-4.07): fresh 1.1966 / 1.1896 / 1.1813; BOL 1.0320 /
  1.0334 / 1.0320; EOL 1.0090 / 1.0116 / 1.0120 (HEU/MEU/LEU); Δk 2.30 / 2.18
  / 2.0 %; Δk per 100 MWd 0.86 / 0.71 / 0.53 %.
- CEA Table 2 (p. F-5.6): 93/45/20: BOL keff (0 Xe) 1.07797 / 1.07819 /
  1.0758; BOL (eq Xe) 1.04041 / 1.04077 / 1.0394; BOL Xe effect 3.55 / 3.53 /
  3.47 %; EOL (0 Xe) 1.05337 / 1.05530 / 1.05468; EOL (eq Xe) 1.01703 /
  1.01896 / 1.01913; EOL Xe effect 3.51 / 3.50 / 3.43 %; BOL→EOL decrease (eq
  Xe) 2.27 / 2.12 / 1.97 %; fresh (0 Xe) 1.202 / 1.195 / 1.187.
- JAERI Table F.6.5 (p. F-6.12, 594, PDF 595), JAERI | ANL: 93 % BOL 1.04199
  | 1.02333, EOL 1.02195 | 1.00038, fresh 1.18104 | 1.18343; 45 % BOL 1.04893
  | 1.02471, EOL 1.03058 | 1.00331, fresh 1.18107 | 1.17817; 20 % BOL 1.05782
  | 1.02127, EOL 1.04122 | 1.00142, fresh 1.18339 | 1.16830. JAERI's
  explanation (p. F-6.2): slower k∞ decrease with burnup and smaller U-238
  epithermal absorption than ANL; different lumped-FP absorption.
- CNEA Table V (p. F-7.09, 617): 93 % BOL 1.03765, EOL 1.01425, fresh 1.20018;
  20 % BOL 1.03316, EOL 1.01300, fresh 1.18150. Table V′ (p. F-7.10, 618): 93 %
  BOL 1.03620, EOL 1.01278; 20 % BOL 1.03334, EOL 1.01348 (fresh not given).
  Table 2-16 uses Table V.

### 1.3 Cell k∞ (fresh standard cell)

| Lab | 93 % | 45 % | 20 % | Source |
|---|---|---|---|---|
| ANL (EPRI-CELL, burnup 0 %) | 1.73698 | 1.70442 | 1.65475 | Table 8, p. F-1.15 (461, PDF 465) |
| EIR (WIMS-D1, φ 4.1e13, 0 MWd) | 1.74966 | 1.70057 | 1.63565 | Table 5a, p. F-3.10 (494, PDF 498) |
| OSGAE (WIMS-D, Table 3) without Xe | (1.743) | (1.707) | (1.657) | Table 3, p. F-4.06 (536, PDF 539) |
| OSGAE with Xe equilibrium, 0 % | 1.669 | 1.637 | 1.593 | same |
| CNEA (WIMS-D, pitch conservation) | 1.74221 | — | 1.65257 | Table IV, p. F-7.09 (617) |

Only OSGAE states the xenon state of the 0 % value; the ANL, EIR and CNEA 0 %
values sit close to OSGAE's Xe-free values, but their Xe state is not stated
(cf. U-090 of Chapter 10). CEA (Fig. 2), INTERATOM (Fig. F.2.2) and JAERI
(Fig. F.6.4) give k∞ only as curves. Full ANL k∞ at 5 % steps to 50 % and EIR
Tables 5a/5b (two flux levels, with MWd) are on the cited pages.

## 2. ICSBEP C/E values

### 2.1 ENDF/B-VIII.0 paper (Brown et al. 2018, key `brown2018endf`)

Open copy https://pages.github.rpi.edu/danony/html/Papers/2018/NDS/ENDF_B_VIII_0.pdf
(8,640,248 bytes, 142 pages; PDF page = journal page), accessed 2026-11-21.

- §XII.A, p. 81: keff testing with MCNP6, 50 million active histories (10,000
  per cycle, 25 warm-up + 5000 active cycles); ACE files by NJOY2016, 0.1 %
  reconstruction, 293.6 K; URR probability tables by PURR (32 bins, 64
  ladders). C/E is used because "a unity keff for every benchmark calculation
  is not expected"; calculated uncertainties from covariances "are not
  provided".
- p. 82: "In total 247 LCT assemblies were modeled and an average keff C/E of
  0.9992 was obtained with a population standard deviation of 0.0027 with the
  E80 data files. These results are virtually identical to the 0.9995 ± 0.0026
  values obtained with E71." HST regression (Fig. 162, 45 assemblies):
  intercept 0.9999 ± 0.0032, slope −0.0008 ± 0.0085 (95 % CI).
- Table XLIV, p. 104: only fast metal benchmarks (HMF1, HMF28, MMF1, PMF1,
  PMF6, UMF1, UMF6) with benchmark keff ± unc. and MCNP6/Mercury/Ardra keff —
  no thermal LEU rows.
- Table XLVIII (Appendix B), pp. 135–142: "Summary of criticality keff C/E
  changes between ENDF/B-VII.1 (E71) and ENDF/B-VIII.0 (E80)". Columns:
  Name | E71 keff C/E | E80 keff C/E. E71 = MCNP6's .80c/.20t files; E80 =
  "beta5" files of Fall 2017, "substantially equivalent" to the final release
  (text p. 135). NO benchmark keff, NO benchmark uncertainty, NO Monte Carlo σ.
  LEU-COMP-THERM block p. 139, e.g. (read on the page image): LCT1.1 0.99975 |
  0.99983; LCT2.1 0.99875 | 0.99873; LCT6.1 1.00005 | 0.99949; LCT7.1 0.99750
  | 0.99677; LCT8.1 0.99990 | 1.00005; LCT9.1 0.99911 | 0.99908; LEU-SOL-THERM
  p. 139: LST4.1 1.00096 | 1.00141; LST7.1 0.99886 | 0.99937; LST20.1 1.00039
  | 1.00026; LST21.1 0.99957 | 0.99941.

So the 2018 paper has no table with E ± σ_E and C ± σ_C for thermal LEU
cases. The open alternative below has them.

### 2.2 ENDF/B-VIII.1 paper (Nobre et al. 2026, key `nobre2026endf`) — Table LIX

Accepted version arXiv:2511.03564v2 (28 Apr 2026), https://arxiv.org/pdf/2511.03564v2
(115,588,742 bytes, 224 pages), accessed 2026-11-21. Published as Nucl. Data
Sheets 210 (2026) 1–224, doi:10.1016/j.nds.2026.04.001 (Crossref). Page and
table numbers below are those of the arXiv v2 PDF (printed page = PDF page);
the journal's pagination/numbering was not checked.

- §XIV.A.2, p. 131: all benchmark inputs run with MCNP 6.3; metrics χ² =
  Σ(C − E)²/E and mean absolute bias Σ|C − E|/N. p. 134: "a slight +70 pcm
  increase in LEU-COMP-THERM (LCT) criticality of the ENDF/B-VIII.1 results
  compared to ENDF/B-VIII.0".
- Appendix B, p. 203: Table LIX "Complete list of validation results of
  ENDF/B-VIII.1 in criticality benchmarks performed by Los Alamos National
  Laboratory" (continuation pages titled "ENDF-6 ENDF/B-VIII.1 criticality
  validation"); kernels used: h-h2o, d-d2o, h-poly, be-met, be-beo/o-beo, grph
  (the "Sd" versions of Be metal and reactor graphite).
- Columns (header on every page): Benchmark | E | unc.E | ENDF/B-VIII.1: C,
  unc.C, C/E | ENDF/B-VIII.0: C, unc.C, C/E. E = benchmark-model keff of the
  ICSBEP evaluation, unc.E = its benchmark uncertainty (1σ), C = calculated
  keff, unc.C = Monte Carlo statistical uncertainty of C. Rows per category in
  the table: LCT 232, LST 20, HST 178, HMT 4 (no IEU-COMP-THERM, no MTR plate
  benchmark).

Rows extracted (pp. 210, 211, 213, 214; checked on the page images):

| Benchmark | E | unc.E | C (VIII.1) | unc.C | C/E (VIII.1) | C (VIII.0) | unc.C | C/E (VIII.0) | p. |
|---|---|---|---|---|---|---|---|---|---|
| LEU-COMP-THERM-001-001 | 0.99980 | 0.00310 | 0.99987 | 0.00009 | 1.00007 | 0.99986 | 0.00009 | 1.00006 | 210 |
| LEU-COMP-THERM-001-002 | 0.99980 | 0.00310 | 0.99916 | 0.00009 | 0.99936 | 0.99894 | 0.00009 | 0.99914 | 210 |
| LEU-COMP-THERM-002-001 | 0.99970 | 0.00200 | 0.99882 | 0.00011 | 0.99912 | 0.99835 | 0.00010 | 0.99865 | 210 |
| LEU-COMP-THERM-002-002 | 0.99970 | 0.00200 | 0.99999 | 0.00011 | 1.00029 | 0.99980 | 0.00011 | 1.00010 | 210 |
| LEU-COMP-THERM-006-001 | 1.00000 | 0.00300 | 0.99979 | 0.00010 | 0.99979 | 0.99948 | 0.00010 | 0.99948 | 211 |
| LEU-COMP-THERM-006-002 | 1.00000 | 0.00300 | 1.00042 | 0.00010 | 1.00042 | 0.99968 | 0.00010 | 0.99968 | 211 |
| LEU-COMP-THERM-007-001 | 1.00000 | 0.00140 | 0.99736 | 0.00011 | 0.99736 | 0.99685 | 0.00011 | 0.99685 | 211 |
| LEU-COMP-THERM-007-002 | 1.00000 | 0.00080 | 0.99913 | 0.00011 | 0.99913 | 0.99900 | 0.00011 | 0.99900 | 211 |
| LEU-COMP-THERM-008-001 | 1.00070 | 0.00120 | 1.00104 | 0.00009 | 1.00034 | 1.00067 | 0.00009 | 0.99997 | 211 |
| LEU-COMP-THERM-009-001 | 1.00000 | 0.00210 | 0.99963 | 0.00010 | 0.99963 | 0.99946 | 0.00010 | 0.99946 | 211 |
| LEU-COMP-THERM-039-001 | 1.00000 | 0.00140 | 0.99699 | 0.00011 | 0.99699 | 0.99632 | 0.00011 | 0.99632 | 213 |
| LEU-COMP-THERM-042-001 | 1.00000 | 0.00160 | 0.99860 | 0.00010 | 0.99860 | 0.99765 | 0.00010 | 0.99765 | 213 |
| LEU-SOL-THERM-004-001 | 0.99940 | 0.00080 | 1.00139 | 0.00009 | 1.00199 | 1.00077 | 0.00009 | 1.00137 | 213 |
| LEU-SOL-THERM-007-001 | 0.99610 | 0.00090 | 0.99546 | 0.00010 | 0.99936 | 0.99531 | 0.00010 | 0.99921 | 214 |
| LEU-SOL-THERM-020-001 | 0.99950 | 0.00100 | 1.00014 | 0.00008 | 1.00064 | 1.00005 | 0.00008 | 1.00055 | 214 |
| LEU-SOL-THERM-021-001 | 0.99830 | 0.00090 | 0.99837 | 0.00009 | 1.00007 | 0.99782 | 0.00009 | 0.99952 | 214 |

The "ENDF/B-VIII.0" columns of this table were computed with MCNP 6.3 and
the current ICSBEP models; they differ slightly from the 2018 Table XLVIII
(e.g. LCT-001-001 C/E 1.00006 here vs 0.99983 there; LCT-006-001 0.99948 vs
0.99949) — cite the source actually used. Benchmark physical descriptions
(what LCT-006 etc. are) were NOT read (the ICSBEP Handbook is distributed on
request by the NEA; not accessed).

## 3. References verified

All accessed 2026-11-21. Existing keys not duplicated: brown2018endf,
koning2019tendl (refs/ch03.bib), iaea_tecdoc233, iaea_tecdoc643v3
(references.bib), duderstadt1976, stacey2018 (refs/common.bib), lamarsh2001
(refs/ch07.bib), kiedrowski2011 (refs/ch11.bib).

| Key | Record | Verified via |
|---|---|---|
| plompen2020jeff | Plompen, Cabellos, De Saint Jean, Fleming, Algora, … (80 authors), "The joint evaluated fission and fusion nuclear data library, JEFF-3.3", Eur. Phys. J. A 56(7), 181 (2020), doi:10.1140/epja/s10050-020-00141-9 | Crossref API |
| iwamoto2023jendl | Iwamoto O., Iwamoto N., Kunieda, Minato, Nakayama, Abe, … (28), "Japanese evaluated nuclear data library version 5: JENDL-5", J. Nucl. Sci. Technol. 60(1), 1–60 (2023), doi:10.1080/00223131.2022.2141903 | Crossref API |
| nobre2026endf | Nobre, Capote, Pigni, Trkov, Mattoon, Neudecker, Brown, Chadwick, … (109), "ENDF/B-VIII.1: Updated Nuclear Reaction Data Library for Science and Applications", Nucl. Data Sheets 210, 1–224 (2026), doi:10.1016/j.nds.2026.04.001; arXiv:2511.03564 (v1 5 Nov 2025, v2 28 Apr 2026 "accepted for publication") | Crossref API; arXiv abstract page |
| jeff2025neutron | Joint Evaluated Fission and Fusion Project (2025), "JEFF-4.0 Evaluated Data: neutron data [Data set]", OECD NEA, doi:10.82555/e9ajn-a3p20. Library released June 2025; "The official journal paper … is currently under preparation" | https://databank.io.oecd-nea.org/data/jeff/40/ and /data/publications/ |
| trkov2018endf6 | ENDF-6 Formats Manual, CSEWG Document ENDF-102, Report BNL-203218-2018-INRE, "Edited by A. Trkov, M. Herman and D. A. Brown", 1 Feb 2018, NNDC BNL; OSTI 1425114, doi:10.2172/1425114 (OSTI lists Trkov and Brown only) | OSTI API; title page of https://www.nndc.bnl.gov/endfdocs/ENDF-102-2018.pdf |
| macfarlane2017njoy | Macfarlane, Muir, Boicourt, Kahler III, Conlin, "The NJOY Nuclear Data Processing System, Version 2016", LA-UR-17-20093 (2017-01-09), doi:10.2172/1338791 | OSTI API record 1338791 |
| romano2015openmc | Romano, Horelik, Herman, Nelson, Forget, Smith, "OpenMC: A state-of-the-art Monte Carlo code for research and development", Ann. Nucl. Energy 82, 90–97 (2015), doi:10.1016/j.anucene.2014.07.048. (Not to be confused with Romano & Forget, "The OpenMC Monte Carlo particle transport code", Ann. Nucl. Energy 51, 274–281 (2013), doi:10.1016/j.anucene.2012.06.040.) | Crossref API |
| lux1991monte | Lux & Koblinger, Monte Carlo Particle Transport Methods: Neutron and Photon Calculations, CRC Press, 1991, ISBN 0-8493-6074-9; reissue doi:10.1201/9781351074834 (2018) | Open Library; Crossref |
| woodcock1965gem | Woodcock, Murphy, Hemmings, Longworth (UKAEA Risley), "Techniques used in the GEM code for Monte Carlo neutronics calculations in reactors and other systems of complex geometry", Proc. Conf. Application of Computing Methods to Reactor Problems, May 17–19 1965, ANL-7050, pp. 557–579 (paper presented by E. R. Woodcock); proceedings OSTI 4621207, doi:10.2172/4621207 | OSTI API; full text of the proceedings (contents page and pp. 557, 579 read) |
| brown2006shannon | F. B. Brown, "On the use of Shannon entropy of the fission distribution for assessing convergence of Monte Carlo criticality calculations", PHYSOR-2006, Vancouver, 10–14 Sep 2006, ANS, ISBN 0-89448-697-7; LA-UR-06-3737 | OSTI record 22039478 (title, conference, ISBN); LA-UR number from the LANL MCNP reference file name (mcnp.lanl.gov not reachable from here) |
| lawrence1986nodal | R. D. Lawrence, Prog. Nucl. Energy 17(3), 271–301 (1986), doi:10.1016/0149-1970(86)90034-X | Crossref |
| smith1986homogenization | K. S. Smith, Prog. Nucl. Energy 17(3), 303–335 (1986), doi:10.1016/0149-1970(86)90035-1 | Crossref |
| ans2008verification | ANSI/ANS-10.4-2008, "Verification and Validation of Non-Safety-Related Scientific and Engineering Computer Programs for the Nuclear Industry" (revision of ANS-10.4-1987); R2016 in the ANS list of standards; R2021 (15 June 2021) per vendor listings | ANS list PDF (https://www.ans.org/file/3422/ANS+List+of+Standards.pdf); R2021 and an "R2026" ANSI listing seen only in search results (vendor pages 403) — re-check (cf. U-002) |
| asme2024nqa1 | ASME NQA-1-2024, "Quality Assurance Requirements for Nuclear Facility Applications", published 24 Jul 2024; software QA = Part II, Subpart 2.7 ("Software Control" in ANS San Diego slides, 21 Jan 2026). ASME's product page now shows "NQA-1 - 2026" with "Restructured Subpart 2.7" (no date) | BSI Knowledge page; ASME product page; ANS San Diego section slides |
| iaea2019ssg2 | IAEA SSG-2 (Rev. 1), Deterministic Safety Analysis for Nuclear Power Plants, 2019, STI/PUB/1851, ISBN 978-92-0-102119-9. Section 5 "Use of computer codes for deterministic safety analysis" pp. 31–40: verification 5.14–5.20 (p. 34), validation 5.21–5.39 (p. 35), input data qualification 5.40, documentation 5.41–5.43 (p. 39) | PDF https://www-pub.iaea.org/MTCD/Publications/PDF/PUB1851_web.pdf (imprint and contents) |
| iaea2022ssg20 | IAEA SSG-20 (Rev. 1), Safety Assessment for Research Reactors and Preparation of the Safety Analysis Report, 2022, STI/PUB/1981, ISBN 978-92-0-141521-9 (pdf 978-92-0-141621-6). Para. A.16.20 "Computational models" (p. 93): models must be shown applicable, to "represent all important physical phenomena", "properly verified", conservative for AOO/DBA, best estimate for DEC | PDF https://www-pub.iaea.org/MTCD/Publications/PDF/PUB1981_web.pdf |
| nea2024icsbep | ICSBEP Handbook 2022-23, OECD (data set) doi:10.1787/3541ea43-en (issued 2024-11-15); doc series NEA/NSC/DOC(95)03 (e.g. "NEA/NSC/DOC(95)03/I (2020)" in the ENDF/B-VIII.1 reference list). NEA news pages (search results only, oecd-nea.org returns 403) announce a 2024 edition (published Dec 2025) and a 2025 edition (nine volumes) | Crossref (prefix 10.1787) |
| nea2024irphe | IRPhE Handbook 2022-2023, doi:10.1787/a4c83b65-en (issued 2024-07-18) | Crossref |
| oberkampf2010verification | Oberkampf & Roy, Verification and Validation in Scientific Computing, Cambridge UP, 2010, doi:10.1017/CBO9780511760396 | Crossref |
| bell1970nuclear | Bell & Glasstone, Nuclear Reactor Theory, Van Nostrand Reinhold, New York, 1970, ISBN 0-442-20684-4 | Open Library |

### Not verified / open

- ICSBEP 2024 and 2025 editions: seen only in search-result snippets of NEA
  pages (403 to scripts); latest DOI-registered edition is 2022-23.
- ANSI/ANS-10.4 reaffirmation year: R2016 verified; R2021 and a possible R2026
  only from vendor listings in search results.
- NQA-1-2026: listed on the ASME page without a publication date.
- JEFF-4.0 journal paper: not yet published (NEA Data Bank page).
- Brown 2006 LA-UR-06-3737: the LANL PDF host was unreachable; the number is
  taken from the file name in search results.
- TECDOC-233: INTERATOM's data library and the number of diffusion groups used
  for the benchmark are not stated in F-2/C; VIM's data library is not stated
  in the F-1 pages read; the xenon state of ANL/EIR/CNEA 0 % k∞ is not stated.
- ENDF/B-VIII.1 Table LIX page/table numbers are those of arXiv v2; not
  checked against the journal version.

## 4. ENDF/B-VIII.0 files read for the chapter (written 2026-11-27 from the overlay)

Source: ENDF/B-VIII.0 neutron sublibrary as distributed by NNDC (archive
`zips/ENDF-B-VIII.0_neutrons.zip` on the NNDC ENDF site), members
`n-001_H_001.endf`, `n-008_O_016.endf`, `n-013_Al_027.endf`,
`n-092_U_235.endf`, `n-092_U_238.endf`, read by HTTP range requests on
2026-11-21 (the previous session; the scratch copies are gone and were not
needed again). Evaluation reference: Brown et al. 2018 (`brown2018endf`);
format: ENDF-6 manual (`trkov2018endf6`). Everything used is stored in
`data/nuclear.d/ch16.yml` (key `data_ch16`), each block with its own
`source` field:

- `h1_capture_record`: the first lines of H-1 MF3/MT102 as printed (HEAD,
  TAB1 control record, NBT = [33, 153], INT = [5, 2], 153 points), the first
  (E, σ) pairs, and the H-1 elastic value 20.43608 b at 0.0253 eV; header
  lines of MF1/MT451. Lesson 16-c-endf reads them.
- `nu_bar`: U-235 and U-238 MF1/MT452 (LNU = 2, lin-lin) tables.
- `resolved_range` / `unresolved_range`: MF2/MT151 range records — U-235
  RRR to 2.25 keV (LRF 3 = Reich–Moore), URR 2.25–25 keV; U-238 RRR to
  20 keV, URR 20–149.0087 keV; Al-27 RRR to 845 keV (LRF 3), no URR.
- `file_stats`: line counts, bytes and number of MF3 sections of the five
  files (H-1 8,832 lines / 3 sections … O-16 550,968 / 66).

No value was typed from memory; the overlay numbers were parsed from the
files by the Chapter 16 programs of the previous session.

## 5. Notes added during the 2026-11-27 resume

- OpenMC is not installed in this environment (`import openmc` fails), so
  WE 16-2 presents `companion/ch16/openmc_platecell.py` as an explained
  listing only; no OpenMC output is quoted. The chapter's own slab Monte
  Carlo (delta tracking) and MOC solve the same cell with the three-group
  teaching library (A-300).
- MCNP is named only by purpose (brief §3.2 source rule).
