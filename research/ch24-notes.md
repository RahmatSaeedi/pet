# Chapter 24 research notes: research-reactor materials

Access date for every URL below: 2026-11-28.
Status key: Y = read in the source itself; Y(s) = seen only in a search snippet / secondary listing; N = not verified.
Format per fact: quantity | value | citation | URL opened | status | location in source.

## SUMMARY (most important verified values; details and page numbers in the sections below)

| # | quantity | value | source | status |
|---|---|---|---|---|
| 1 | Griess oxide correlation | X(mils) = 443 theta(h)^0.778 exp(-4600/T_K), pH 5.0; coefficient 1200 for pH 5.7-7.0; T = oxide-WATER interface (surface) temperature; valid 1-2e6 Btu/(h ft2) | ORNL-3541 (1964), OSTI 4077613 | Y |
| 2 | Griess in um | 11,252 (pH 5.0) / 30,480 (pH 5.7-7.0) x exp(-4600/T) t^0.778 | Kim et al. JNM 529 (2020) 151926, OSTI 1606400 | Y |
| 3 | Boehmite conductivity | 1.3 +/- 0.2 Btu/(h ft F) = 2.25 W/(m K) (measured, Griess); Kim model 2.25 W/(m K) for x <= 25 um, 2.25 - 0.016(x - 25) to 100 um | ORNL-3541; Kim 2020 | Y |
| 4 | Pawel ANS correlation | dx/dt = k/x^0.351 um/h, k = 6.992e5 exp[-7592/(T_coolant + 10 q)], q MW/m2; inlet 39-49 C, 25-28 m/s, pH 5 | ORNL/TM-11517 (1990), OSTI 5780409 | Y |
| 5 | Spallation | Griess: ~2 mils (~51 um); Pawel: no spallation if Delta-T across oxide < 119 C ("spalling at a particular thickness is false") | ORNL-3541; ORNL/TM-11517 | Y |
| 6 | Boehmite density / growth | 3.02 g/cm3 (Ervin & Osborn as quoted); 1 mil Al corroded -> 2 mils product; ~70 % retained | ORNL-3230, ORNL-3541 | Y |
| 7 | NRT | N_d = 0.8 T_d/(2E_d) for T_d > 2E_d/0.8; 1 for E_d..2E_d/0.8; 0 below E_d | Nordlund et al. Nat. Commun. 9 (2018) 1084 | Y |
| 8 | Robinson/Lindhard fit | T_dam = E/[1 + k g(eps)], g = 3.4008 eps^(1/6) + 0.40244 eps^(3/4) + eps, k = 0.1337 Z^(1/6)(Z/A)^(1/2) | NRT 1972 draft, OSTI 4560956 | Y (OCR) |
| 9 | E_d (ASTM E521, as quoted) | Al 25, Cu 30, Ni 40 eV (E521-96(2009)); current edition E521-25a | arXiv:2408.15779; ASTM store page | Y(s)/Y |
| 10 | arc-dpa Fe | b = -0.568, c = 0.286, E_d 40 eV; Al (systematics) E_d 27 eV, c 0.44 | Nordlund 2018 Table 1; Konobeyev 2017 | Y |
| 11 | Al-27 capture / Si production | 0.231 +/- 0.003 b (Atlas); Farrell 230 mb -> ~0.23 at.% Si per 1e22 n/cm2 thermal (derived) | PM2012; ORNL/TM-1999/208 | Y / derived |
| 12 | 6061-T6 | YS 241 / UTS 290 MPa (spec), 12-18 % elongation; Mg 0.8-1.2, Si 0.4-0.8 wt %; HFIR HB-4: ~3e27 n/m2 thermal, no cracking; ~5 % elongation retained >= 1.3e27 n/m2 | ORNL/TM-1999/208 | Y |
| 13 | Dispersion fuel swelling | U3Si2 6.2 %, UAlx 6.0 % per 1e27 fissions/m3 of particle; blister threshold U3Si2 788-848 K; ORR burnups up to 98 % U-235 | NUREG-1313 (1988), OSTI 6830338 | Y |
| 14 | UAlx phases | UAl2 8.1, UAl3 6.8, UAl4 5.7 +/- 0.3 (6.1 theor.) g/cm3; meat UAlx = 60/40 UAl3/UAl4 -> 6.4 g/cm3, x ~ 3.8 | Matos & Snelgrove, TECDOC-643 Vol. 4 App. I-1.1 | Y |
| 15 | Be poisoning chain | Be-9(n,alpha)He-6 (thr ~0.7 MeV) -> Li-6 (0.8 s); Li-6(n,t) 950 b; T 12.33 a -> He-3; He-3(n,p) 5327 b | MARIA IAE-40/A (1999); ORNL/TM-2009/188 | Y |
| 16 | HFIR He-3 outage effect | Delta k/k -0.43 % (96 d), -1.69 % (384 d), -2.69 % (730 d) | ORNL/TM-2009/188 Table 3 | Y |
| 17 | Be swelling / replacement | Delta L/L = 0.00185 per 1e22 n/cm2 (E > 1 MeV), < 75 C, valid < 6.4e22; BR2 limit 6.4e22, Petten ~5e22; He ~22 cm3 STP per cm3 per 1e22 | SAFARI-1 paper, IAEA P1575 | Y |
| 18 | Be properties | 1.85 g/cm3, solidus 1287 C, k 216 W/(m K) at 25 C, E 290 GPa | Materion DS-HPP-610 (2024) | Y |
| 19 | Concrete | strength loss above 1.0e19 n/cm2 (Field et al. 2015, as quoted); gamma threshold not verified | ORNL/LTR-2015/82 | Y (secondary) |
| 20 | 304L / 316L | 304L Cr 18-20, Ni 8-12, C <= 0.03; 316L Cr 16-18, Ni 10-14, Mo 2-3; 8.03 g/cm3; 304L typical YS 276 MPa | Cleveland-Cliffs bulletins (2021) | Y |


---

## 1. Aluminium cladding oxide (boehmite) growth

### Source A (open, read in full text)
Yeon Soo Kim, H.T. Chae, S. Van den Berghe, A. Leenaers, V. Kuzminov, A.M. Yacout, "Aluminum cladding oxide growth prediction for high flux research reactors", Journal of Nuclear Materials 529 (2020) 151926, DOI 10.1016/j.jnucmat.2019.151926 (Crossref-verified). Open accepted manuscript on OSTI: https://www.osti.gov/servlets/purl/1606400 (OSTI ID 1606400). Opened and text-extracted with pdftotext. NOTE: the equations are partly rendered as graphics in the PDF; minus signs and fraction bars were lost in the text extraction. Signs marked "(sign inferred)" below are restored from physical sense (Arrhenius decay), not read directly.

Its references for the Griess model:
- [1] J.C. Griess, H.C. Savage, J.L. English, "Effect of heat flux on the corrosion of aluminum by water. Part IV. Tests relative to the Advanced Test Reactor and correlation with previous results", ORNL-3541, 1964.
- [2] J.C. Griess, H.C. Savage, J.G. Rainwater, T.H. Mauney, J.L. English, "Effect of heat flux on the corrosion of aluminum by water. Part III. Final report on tests relative to the High Flux Isotope Reactor", ORNL-3230, Oak Ridge National Laboratory, 1961.
- [4] R.E. Pawel, G.L. Yoder, D.K. Felde, B.H. Montgomery, M.T. McFee, 36(1/2) (1991) 175 [journal name missing in the reference list; this is Nuclear Technology? -- N, not checked].
- [5] R.E. Pawel, D.K. Felde, J.A. Clinard, T.A. Thornton, Corrosion 93 (1993) 188/1.
- [6] C.B. Lee, D.S. Sohn, "Evaluation of the corrosion behavior of the aluminum cladding in the KMRR fuel", J. Korean Nucl. Soc. 26(4) (1994) 526.
- [7] Yeon Soo Kim, G.L. Hofman, A.B. Robinson, J.L. Snelgrove, N. Hanan, J. Nucl. Mater. 378 (2008) 220. Crossref: "Oxidation of aluminum alloy cladding for research and test reactor fuel", J. Nucl. Mater. 378 (2008) 220-228, DOI 10.1016/j.jnucmat.2008.06.032 (paywalled; correlations below are as re-stated by Source A, section 4.2, "A brief summary of the model from Ref. [7]").
- [13] G.L. Yoder, N.C.J. Chen, D.K. Felde, W.R. Nelson, R.E. Pawel, Nucl. Eng. Des. 136 (1992) 401 (oxide spallation criterion).

| quantity | value | source / location | status |
|---|---|---|---|
| Griess correlation, form | x = C · exp(-4600/T) · t^0.778 ; x = oxide thickness in micrometres, t = time in hours, T = "cladding surface temperature in K" (Source A wording) | Source A, Sec. 4.1, Eq. (6), p. 10 of manuscript | Y (minus sign in exponent inferred; numbers 4,600 and 0.778 read) |
| Griess constant C, pH = 5.0 | 11,252 | Source A Eq. (6) | Y |
| Griess constant C, 5.7 <= pH <= 7.0 | 30,480 | Source A Eq. (6) | Y |
| Griess model heat-flux dependence | none: "it is independent of the effect of heat flux" (Source A); "Its inability to take into account the heat flux and pH is another disadvantage" | Source A Sec. 4.1 and Sec. 6 discussion | Y |
| Griess basis | out-of-pile loop data for HFIR and ATR conditions (ORNL-3230, ORNL-3541) | Source A Sec. 4.1 | Y |
| KAERI-modified Griess | x = C exp(-4600/T) t^0.778 · f_q, same C values; f_q = 0.20836 + 0.18915 q for q >= 2.16 MW/m2 (inequality direction partly lost in extraction), f_q = 0.2 for q < 2.16 MW/m2 ; q in MW/m2. Griess found to over-predict when heat flux < 3.18 MW/m2 (HANARO) | Source A Sec. 4.2, Eqs. (7)-(8), ref [6] Lee & Sohn 1994 | Y (inequality signs reconstructed; check: f_q(2.16)=0.617, so the 0.2 branch probably applies below a lower bound -- treat as N for exact branch limits) |
| Kim (2008) rate law | dx/dt = k t^(-p) (power law; sign of exponent inferred); integrated: x = [x0^(p+1) + (p+1) k t]^(1/(p+1)) | Source A Eqs. (9)-(10) | Y (signs inferred) |
| Kim (2008) rate-law power p | p = 0.12 + 9.22 exp(-Cs / 6.82e-9) (sign inferred) | Source A Eq. (11) | Y(digits) / sign inferred |
| Kim (2008) oxide solubility Cs | Cs = exp(13.79 - 1211.16/T_x/w) · (0.041 H^2 - 0.41 H + 0.07) [H = coolant pH, T_x/w = oxide-water interface temperature in K; the operator between the two factors and signs inside the bracket were lost in extraction -- N for exact signs]; valid 25-300 C, pH <= 7.0 | Source A Eq. (12) | Y(digits) / signs N |
| Kim (2008) rate constant k | k = 3.9e5 exp[ -6071 / (T_x/w + A·B·q·x/k_T) ] ; T_x/w in K, q surface heat flux in MW/m2, x oxide thickness in um, k_T oxide conductivity W/m K, A velocity augmentation factor, B correction constant | Source A Eq. (13), p. 11 | Y (minus sign inferred) |
| Kim velocity factor A | A = 0.43 + 3.21 / (1 + exp[-(v_c - 13.39)/3.60]) (sigmoid; signs inferred), v_c coolant velocity m/s, valid 3-28 m/s | Source A Eq. (14) | Y(digits) |
| Kim constant B | B = 0.37 for AA6061 and ATR data | Source A p. 12 | Y |
| Oxide (effective) thermal conductivity used by Kim model | k_T = 2.25 W/m K for x <= 25 um; k_T = 2.25 - 0.016 (x - 25) for 25 <= x <= 100 um | Source A Eqs. (15)-(16) | Y |
| Oxide vs Al conductivity | oxide conductivity "about two orders of magnitude lower than aluminum"; "a 10-um thick oxide at a heat flux of 450 W/cm2 increases the fuel temperature by approximately 20 C" | Source A Introduction p. 2 | Y |
| Revised Kim model (2020) | k = 4.5e3 exp[ -4340 / (T_x/w + A q / k_T) ] (x and B removed); pre-exponential depends on HTC correlation used: Table 3 lists 3.2e3, 4.5e3, 5.8e3, 9.5e3 for Dittus-Boelter, Colburn, Sieder-Tate, KAERI (column alignment garbled in extraction; text says Eq.(17) uses 4.5e3 with Colburn, so likely DB 3.2e3, Colburn 4.5e3, ST 5.8e3, KAERI 9.5e3 -- verify on PDF) | Source A Eq. (17), Table 3 | Y (Colburn value), others Y with alignment caveat |
| Revised Kim model validity | cladding surface temperature 25 <= T <= 160 C; 5.0 <= pH <= 7.0; 3.0 <= v_c <= 20.0 m/s | Source A Sec. 5, p. 17 | Y |
| Spallation criterion | spallation criterion for SELENIUM plates "~60 um estimated using the criterion by Yoder [13]"; oxide ~35 um at very high heat flux may crack; measured oxides 20-45 um near peak swelling, 5-10 um at plate ends | Source A Sec. 2.2, p. 5-6 | Y |
| BR2 test conditions (context) | coolant inlet 38 C, coolant speed 12 m/s, pH 6.2, peak heat flux 294-472 W/cm2 | Source A Table 1 | Y |
| Oxide composition | boehmite (Al2O3·H2O) major part; bayerite (Al2O3·3H2O) at outer surface | Source A Introduction | Y |

### Source B (primary Griess report, read in full text)
J.C. Griess, H.C. Savage, J.L. English, "Effect of heat flux on the corrosion of aluminum by water. Part IV. Tests relative to the Advanced Test Reactor and correlation with previous results", ORNL-3541, Oak Ridge National Laboratory, February 1964. OSTI ID 4077613. URL opened: https://www.osti.gov/servlets/purl/4077613 (scanned PDF, 47 pp.; text layer read with pdftotext; equations are images, their structure is read from the surrounding text). "PDF p." = page of the scanned PDF.

| quantity | value | location | status |
|---|---|---|---|
| Griess correlation (original units) | X = a · theta^p · exp(-b/K) with a = 443, p = 0.778, b = 4600; X = corrosion-product (oxide) thickness in **mils**, theta = time in **hours**, K = surface temperature in **kelvin** ("With the Rankine temperature scale, the value of b is 8290") | text p. 26 area (PDF p. 31) and Abstract (PDF p. 8) | Y (the minus sign of the exponent is inside an image; the form m = a exp(-b/K) is clear from context) |
| Conversion to micrometres | 443 mil x 25.4 um/mil = 11,252 um; 1200 x 25.4 = 30,480 um -- exactly the constants used by Kim et al. 2020 (Source A) | arithmetic check | derived |
| pH dependence | pH 5.0 (nitric acid): a = 443; pH 5.7-7.0: coefficient 1200 "instead of 443" (rate 2.7 times greater); pH "not a significant variable within the former range" | Abstract (PDF p. 8), PDF p. 31-32 | Y |
| Temperature variable | "The controlling temperature was that at the aluminum oxide-water interface (surface temperature)" -- i.e. NOT the oxide-metal interface | Abstract (PDF p. 8); PDF p. 26 ("controlling temperature was that at the water interface") | Y |
| Heat-flux validity | correlation valid only for pH 5.0 and heat flux 1 to 2 x 10^6 Btu/(h ft2) [= 3.15-6.31 MW/m2]; below 1 x 10^6 Btu/(h ft2) heat flux per se matters: "considerably lower oxide thicknesses were observed than calculated"; at 0.5 x 10^6 the rate was about half | Abstract; PDF p. 31-32; conclusions 6-8 (PDF p. 39-40) | Y |
| Time exponent | least-squares p = 0.76 +/- 0.06 (270 data sets); 0.778 adopted; independent of heat flux, pH, temperature | PDF p. 26 | Y |
| Velocity | 25 to 45 fps (7.6-13.7 m/s): flow rate not an important variable | PDF p. 31 | Y |
| Oxide (boehmite) thermal conductivity, measured | 1.3 Btu/(h ft F), s.d. +/- 0.2 (80 selected of 136 measurements; all 136: 1.4 +/- 0.3) [1.3 Btu/(h ft F) = 2.25 W/(m K)] | "Thermal Conductivity of Corrosion Product Film" section (PDF p. 22); Abstract | Y (conversion derived: 1 Btu/(h ft F) = 1.7307 W/(m K)) |
| Spallation | boehmite spalled spontaneously "usually about 2 mils thick" (~51 um); 6061 and 1100 showed localized attack after spallation, X-8001 only uniform attack | Abstract (PDF p. 8) | Y |
| Fraction retained | ~70 % of oxidized Al remained on the surface as boehmite, the rest lost to the water; corrosion penetration ~70 % of oxide thickness (oxide/penetration ratio 1.4) | Abstract; PDF p. 35 | Y |
| Boehmite density used | 3.02 g/cm3 "as reported by Ervin and Osborn for boehmite" (G. Ervin Jr., E.F. Osborn, "The system Al2O3-H2O", J. Geology 59 (1951)) | PDF p. 35; also ORNL-3230 | Y (as quoted; Ervin & Osborn not opened) |
| Composition | corrosion product identified as boehmite (alpha-Al2O3·H2O) | PDF p. ~18 | Y |

### Source C (Griess HFIR report)
J.C. Griess, H.C. Savage, J.G. Rainwater, T.H. Mauney, J.L. English, "Effect of heat flux on the corrosion of aluminum by water. Part III. Final report on tests relative to the High Flux Isotope Reactor", ORNL-3230, 20 Dec 1961. OSTI ID 4826330. URL opened: https://www.osti.gov/servlets/purl/4826330. Read only for: corrosion product = boehmite; boehmite density 3.02 g/cm3 (Ervin & Osborn); "for each mil of aluminum corroded, 2 mils of corrosion product would be formed"; only about half of the product remained on the surface. Status Y. (Part II = ORNL-3056, 1961, OSTI 4084602; Part I = ORNL-2939, 1960, OSTI 4160851 -- bibliographic data only, from the OSTI API.)

### Source D (Pawel ANS correlation, read in full text)
R.E. Pawel, G.L. Yoder, C.D. West, B.H. Montgomery, "The development of a preliminary correlation of data on oxide growth on 6061 aluminum under ANS thermal-hydraulic conditions", ORNL/TM-11517, Oak Ridge National Laboratory, June 1990 (DE92 010377). OSTI ID 5780409. URL opened: https://www.osti.gov/servlets/purl/5780409 (62 pp. scan). Note: authors are Pawel, Yoder, West, Montgomery (not Felde).

| quantity | value | location | status |
|---|---|---|---|
| Rate law | dx/dt = k / x^n (um/h), x film thickness in um, t in h | Eq. (1) p. 7; Conclusion Eq. (14) p. 17 | Y |
| Exponent n | n = 0.351 | Eq. (15) p. 17; summary p. 1 | Y |
| Rate constant | k = 6.992E5 exp[-7592/(T_c + 10·phi)] um^(n+1)/h; T_c = LOCAL COOLANT temperature in K, phi = local heat flux in MW/m2 | Eq. (16) p. 17 | Y |
| Implied activation energy | 7592 K x 8.314 J/(mol K) = 63.1 kJ/mol (derived here, not stated in the report) | derived | derived |
| Integrated form | x = [x0^(n+1) + (n+1) k t]^(1/(n+1)) | Eq. (2) p. 8 | Y |
| Validity | coolant inlet 39-49 C, velocity 25-28 m/s, pH 5.0; ANS tests local heat flux 5.2-20.2 MW/m2 | p. 1, p. 9-10 | Y |
| Oxide conductivity assumed | 2.25 W/(m K) ("the present value appears to be quite accurate") | p. 7 (Sec. 4) | Y |
| Griess temperature (as read by Pawel) | "the decisive temperature being taken as the oxide-coolant interface temperature ... regardless of the other experimental variables" | p. 10 | Y |
| Inlet temperature observation | growth rate increases rapidly for inlet >= 57 C; stays low for inlet < 50 C; ANS designers advised inlet < 50 C (history only, not a limit for the book) | p. 1 | Y |
| Spallation criterion | no spallation in 44 cases with metal temperature rise < 114 C; of 17 cases >= 115 C only 3 did not spall; upper limit to avoid spallation: temperature drop across the oxide 119 C (pH 4.5-6.0, heat flux 5-20 MW/m2, inlet 39-80 C). HFIR tests had surmised spalling at ~50 um (2 mils) but "the notion of spalling at a particular thickness is false". Gambill (HFIR/ATR data): spallation at oxide Delta-T 120-130 C | Sec. 9, p. 15-16 | Y |

### Related bibliographic items
- R.E. Pawel, G.L. Yoder, D.K. Felde, B.H. Montgomery, M.T. McFee, "The corrosion of 6061 aluminum under heat transfer conditions in the ANS corrosion test loop", Oxidation of Metals 36 (1991) 175-194, DOI 10.1007/BF00938461 -- Y(s) (search result; paywalled).
- R.E. Pawel, "On the kinetics of the aluminum-water reaction during exposure in high-heat flux test loops. I. A computer program for oxidation calculations", ORNL/TM-10602, Jan 1988 -- Y(s).
- G.L. Yoder, N.C.J. Chen, D.K. Felde, W.R. Nelson, R.E. Pawel, Nucl. Eng. Des. 136 (1992) 401 (spallation criterion) -- Y as reference [13] of Source A; title not checked.
- ORNL/TM-12519: not located (N).

### 1c. Oxide densities and molar masses
| quantity | value | source | status |
|---|---|---|---|
| Boehmite density | 3.02 g/cm3 (Ervin & Osborn 1951, as quoted) | ORNL-3541 PDF p. 35; ORNL-3230 | Y (secondary quote) |
| Boehmite | AlO(OH) = (1/2) Al2O3·H2O; molar mass 59.99 g/mol (computed from standard atomic weights Al 26.982, O 15.999, H 1.008) | computed | derived |
| Bayerite | Al(OH)3 = (1/2) Al2O3·3H2O; molar mass 78.00 g/mol (computed) | computed | derived |
| Bayerite density | not found in an opened source | -- | N |

---

## 2. Displacement damage (NRT, Lindhard/Robinson, E_d, arc-dpa)

### 2a. NRT model
Journal citation (Crossref-verified): M.J. Norgett, M.T. Robinson, I.M. Torrens, "A proposed method of calculating displacement dose rates", Nuclear Engineering and Design 33 (1975) 50-54, DOI 10.1016/0029-5493(75)90035-7 (paywalled, not opened).
Open precursor read in full: M.J. Norgett, M.T. Robinson, I.M. Torrens, "A proposed standard for calculating displacement dose rates", ORNL draft (Solid State Division, August 1972; OSTI record dated 1973-04-30), OSTI ID 4560956, DOI 10.2172/4560956. URL opened: https://www.osti.gov/servlets/purl/4560956 (15-page scan; OCR text partly garbled, constants read from the OCR and cross-checked with the secondary sources below).
Secondary open source for the final NRT formula: K. Nordlund, S.J. Zinkle, A.E. Sand, F. Granberg, R.S. Averback, R. Stoller, T. Suzudo, L. Malerba, F. Banhart, W.J. Weber, F. Willaime, S.L. Dudarev, D. Simeone, "Improving atomic displacement and replacement calculations with physically realistic damage models", Nature Communications 9 (2018) 1084, DOI 10.1038/s41467-018-03415-5 (Crossref-verified; open access). URL opened: https://www.nature.com/articles/s41467-018-03415-5.pdf

| quantity | value | source / location | status |
|---|---|---|---|
| NRT formula (three regions) | N_d(T_d) = 0 for T_d < E_d; = 1 for E_d < T_d < 2E_d/0.8; = 0.8 T_d/(2E_d) for 2E_d/0.8 < T_d < infinity; T_d = damage energy (kinetic energy available for displacements = PKA energy minus energy lost to electronic excitation) | Nordlund 2018, Eq. (1), p. 1-2 | Y |
| Origin of 0.8 | "essentially the Kinchin-Pease model, except that the original kinetic energy term was replaced by the damage energy ... and a factor of 0.8 was introduced to account for more realistic interatomic potentials"; typical E_d 20-100 eV | Nordlund 2018 p. 2 | Y |
| kappa = 0.8 (displacement efficiency) | "K is given the value 0.8, independent of the PKA energy, the target material, or its temperature" (from Torrens-Robinson binary-collision simulations of Cu, Fe, Au, W) | NRT 1972 draft, Sec. 4(b) and Sec. 2(c) | Y |
| Kinchin-Pease (1955) | N_d = E/(2E_d) for 2E_d < E < E_c; = E_c/(2E_d) above E_c | NRT 1972 draft Eq. (1) | Y |
| Robinson fit of Lindhard partition | T_dam = E / [1 + k g(eps)], with g(eps) = 3.4008 eps^(1/6) + 0.40244 eps^(3/4) + eps | NRT 1972 draft Eqs. (5)-(6) | Y (OCR shows "3.4008 e^1/6 + 0.40244 e^3/4 + e"; exponents read as 1/6 and 3/4) |
| k (Lindhard electronic stopping constant), monatomic form | k = 0.1337 Z1^(1/6) (Z1/A1)^(1/2) | NRT 1972 draft Eq. (7) | Y |
| reduced energy eps | eps = [A2 E/(A1 + A2)] · [a/(Z1 Z2 e^2)], a = screening length (9 pi^2/128)^(1/3) a0 (Z1^(2/3) + Z2^(2/3))^(-1/2) with a0 Bohr radius | NRT 1972 draft Eqs. (8)-(9) | Y for eps form; the screening-length constant (9pi^2/128)^(1/3) is garbled in the OCR -> treat as Y(s)/N until checked |
| The often-quoted "0.0793" general (Z1 != Z2) form of k_L and eps = E/(86.931 Z^(7/3)) eV shortcut | NOT found in the opened sources | -- | N |
| Validity | Lindhard formulation strictly for monatomic systems (Z1 = Z2) and energies below about 25 Z1^(4/3) A1 keV; "Neutron damage calculations in light elements such as Be in a fission neutron spectrum or C in a D-T fusion neutron spectrum would be of limited reliability" | NRT 1972 draft Sec. 5 | Y (exponent 4/3 garbled in OCR: Y(s)) |
| E_d choice in the draft | single E_d = 40 eV proposed irrespective of target -> N_d = 10 E_Damage(keV); bcc Fe MD/BCA match at average threshold 37 eV | NRT 1972 draft Sec. 3 and 4(d) | Y (draft only; the 1975 paper uses material-specific E_d) |
| NRT overestimate | actual defect production ~1/3 of NRT (factor 3-4 overestimate) in energetic cascades in metals; atomic mixing ~30x larger than dpa | Nordlund 2018 abstract, p. 2, Fig. 2 | Y |

### 2b. arc-dpa (Nordlund et al. 2018)
| quantity | value | location | status |
|---|---|---|---|
| arc-dpa | N_d,arcdpa(T_d) = 0 (T_d < E_d); 1 (E_d < T_d < 2E_d/0.8); (0.8 T_d/(2E_d)) xi_arcdpa(T_d) (2E_d/0.8 < T_d) | Nordlund 2018 Eq. (6) | Y |
| efficiency | xi_arcdpa(T_d) = [(1 - c_arcdpa)/(2E_d/0.8)^b_arcdpa] T_d^b_arcdpa + c_arcdpa | Eq. (7) | Y |
| Table 1 constants | Fe: E_d 40 eV, b -0.568 +/- 0.020, c 0.286 +/- 0.005; Cu: 33 eV, -0.68 +/- 0.05, 0.16 +/- 0.01; Ni: 39, -1.01 +/- 0.11, 0.23 +/- 0.01; Pd: 41, -0.88 +/- 0.12, 0.15 +/- 0.02; Pt: 42, -1.12 +/- 0.09, 0.11 +/- 0.01; W: 70, -0.56 +/- 0.02, 0.12 +/- 0.01 (s.e.m.). rpa: b_rpa (eV) Fe 1018 +/- 145 ... ; c_rpa Fe 0.95 +/- 0.04 | Nordlund 2018 Table 1 (p. 6) | Y |
| Aluminium arc-dpa parameters | NOT in Nordlund 2018 Table 1 (no Al) | -- | N in Nordlund |
| Al (systematics) | A.Yu. Konobeyev, U. Fischer, Yu.A. Korovin, S.P. Simakov, "Evaluation of effective threshold displacement energies and other data required for the calculation of advanced atomic displacement cross-sections", Nuclear Energy and Technology 3 (2017) 169-175, DOI 10.1016/j.nucet.2017.08.007 (open access CC BY-NC-ND). URL opened: https://publikationen.bibliothek.kit.edu/1000076502/4841844 . Al: averaged threshold E_d = 27 +/- 5 eV ("A" = adopted), effective displacement energy E_d,eff = 61 +/- 12 eV (A), c_arcdpa = 0.44 +/- 0.13 | Tables 4, 6, 7 (p. 172) | Y |
| Same table, other elements (averaged E_d, eV) | Be 31 +/- 6; C 69 +/- 14; Mg 20 (A); Al 27 (A); Si 37; Ti 30 (A); Cr 40 (A); Mn 33; Fe 40 (A); Co 36 (A); Ni 33 (A); Cu 30 (A); Zn 29 (A); Zr 40 (A); Nb 78 (A); Mo 65 (A); W 90 (A) | Konobeyev 2017 Table 4 | Y (note: these are Konobeyev's averaged-threshold evaluations, not ASTM values) |
| E_d,eff (Table 6) | Be 68 +/- 17; C 97 +/- 27; Cr 109 +/- 22; Fe 129 +/- 26 (A); Ni 142 +/- 38 (A); Cu 99 +/- 20 (A); Zr 57 +/- 11 (A) | Table 6 | Y |
| c_arcdpa (Table 7) | Be 0.46 +/- 0.14; C 0.71 +/- 0.24; Al 0.44 +/- 0.13; Cr 0.37 +/- 0.10; Fe 0.31 +/- 0.09; Ni 0.23 +/- 0.08; Cu 0.30 +/- 0.09; Zr 0.70 +/- 0.20 | Table 7 | Y |
| b_arcdpa where no MD exists | b_arcdpa = -1.0 used for materials without MD data (studied range -1.5 to -0.2) | Konobeyev 2017 p. 173-174, Table 10 caption | Y |
| Spectrum-averaged efficiency, W in HFIR | ~0.24-0.26 (W, four libraries) | Konobeyev 2017 Table 9 | Y |
| IAEA CRP summary | "Ratio of survived primary defects to NRT (Efficiency Function)", IAEA NDS CRP "Primary Radiation Damage Cross Sections", Aug 2014-Feb 2016, https://www-nds.iaea.org/CRPdpa/Efficiency.pdf (opened): restates Eqs. and Table 1 (Fe 40 eV b -0.568 c 0.286; W 70 eV b -0.564 c 0.119); Zr hcp E_d 40 eV (Lazarev) | p. 1-2 | Y |

### 2c. ASTM E521 and displacement thresholds
| quantity | value | source | status |
|---|---|---|---|
| Current ASTM E521 edition | ASTM E521-25a, "Standard Practice for Investigating the Effects of Neutron Radiation Damage Using Charged-Particle Irradiation", status Active, page last updated 30 June 2025; E521-23 is now Historical | https://store.astm.org/e0521-25a.html and https://store.astm.org/e0521-23.html (opened; scope only, no table) | Y (designation/title/status) |
| ASTM E521 recommended E_d values | Cu 30 eV, Al 25 eV, Ni 40 eV ("The ASTM recommends as the effective TDEs 30, 25 and 40 eV for Cu, Al and Ni") citing "ASTM Standard E521-96 (2009)" | secondary: arXiv:2408.15779 ("Fast and accurate machine-learned interatomic potentials for large-scale simulations of Cu, Al and Ni"), opened https://arxiv.org/pdf/2408.15779, Sec. on TDE, ref. [74] | Y (secondary quote of the 1996/2009 edition; the E521 table itself not opened) |
| ASTM E521 values for Fe, Cr, Be, C, Zr | not verified (the standard is paywalled; iteh preview returned 404) | -- | N (commonly quoted Fe 40, Cr 40, Zr 40 eV: unverified) |
| Al displacement energy (Farrell) | "The kinetic energy required to recoil an aluminum atom from its site is about 25 eV" | Farrell ORNL/TM-1999/208, p. 24-25 (see Sec. 3) | Y |
| OECD/NEA report | K. Nordlund et al., "Primary Radiation Damage in Materials. Review of Current Understanding and Proposed New Standard Displacement Damage Model to Incorporate in Cascade Defect Production Efficiency and Mixing Effects", NEA/NSC/DOC(2015)9, OECD Nuclear Energy Agency, Paris, 2015, pp. 1-86 (bibliographic data as cited in Nordlund 2018 ref. 24 and IAEA CRP doc ref. 1). PDF at https://cms.oecd-nea.org/upload/docs/application/pdf/2020-01/nsc-doc2015-9.pdf could not be downloaded (DNS failure / 403) | Y(s) (bibliographic only) |
| Journal companion | K. Nordlund et al., "Primary radiation damage: A review of current understanding and models", J. Nucl. Mater. 512 (2018) 450 (as cited in arXiv:2408.15779 ref. [69]) | Y(s) |

### 2d. dpa per fast fluence for aluminium
| quantity | value | source | status |
|---|---|---|---|
| Al neutron displacement cross section | "The displacement cross section for neutrons with energies > 1 MeV is more than 1100 b"; for 0.8 MeV electrons in Al 25 b | Farrell ORNL/TM-1999/208 p. 25 (his refs [44],[45]) | Y |
| implied dpa per fluence (E > 1 MeV) | dpa = sigma_d x fluence: 1100e-24 cm2 x 1e21 n/cm2 = 1.1 dpa, i.e. ~1 dpa per ~9e20 n/cm2 (E > 1 MeV) -- DERIVED here from Farrell's ">1100 b", only an order-of-magnitude statement | derived | derived |
| Explicit "1 dpa = ... n/cm2 (E>0.1 MeV)" for Al in HFIR/MTR | not found in an opened source | -- | N |

---

## 3. Aluminium alloys in research reactors

### Sources read
- [F99] K. Farrell, "Materials selection for the HFIR cold neutron source", ORNL/TM-1999/208, Oak Ridge National Laboratory (OSTI record dated 2001-08-24), OSTI ID 786477. URL opened: https://www.osti.gov/servlets/purl/786477 (text layer read). Page numbers = printed report pages.
- [F94] K. Farrell, "A spectral effect on phase evolution in neutron-irradiated aluminum?", CONF-941144-112 (1994), OSTI ID 36691. URL opened: https://www.osti.gov/servlets/purl/36691 (scan, 6 pp.; pages viewed as images).
- [NIST] NIST Cryogenic Technologies Group, "Material Properties: 6061-T6 Aluminum (UNS A96061)", https://trc.nist.gov/cryogenics/materials/6061%20Aluminum/6061_T6Aluminum_rev.htm (opened).
- [WP] Wikipedia, "6061 aluminium alloy", https://en.wikipedia.org/wiki/6061_aluminium_alloy (opened; secondary, it cites ASTM B209M-14 for composition and ASM Handbook Vol. 2 (1990) for density). Use only as a pointer to the primary standard.
- MatWeb / ASM (asm.matweb.com, matweb.com) refused automated access (connection refused / 403).

| quantity | value | source / location | status |
|---|---|---|---|
| 6061-T6 specification strength | yield 241 MPa, UTS 290 MPa at room temperature (T6 and T651 specification); typical elongation 12-18 % | F99 p. 13 (Sec. 4.1) | Y |
| 6061 in ASME code | 6061 T6/T651 "approved for use in construction of Class 1 nuclear, welded, primary pressure vessels under the ASME boiler and pressure vessel code for applications at temperatures less than 150 C, Code Case N-519" | F99 p. 13 | Y (code fact; not a limit for the book) |
| 6061 major alloying elements | Mg 0.8-1.2 wt %, Si 0.4-0.8 wt %; small Fe, Cu, Cr, Ti, Zn | F99 p. 13 | Y |
| 6061 full composition (ASTM B209M-14 per WP) | Mg 0.80-1.20; Si 0.40-0.80; Fe <= 0.70; Cu 0.15-0.40; Cr 0.04-0.35; Zn <= 0.25; Ti <= 0.15; Mn <= 0.15; others 0.05 each / 0.15 total; Al balance (95.85-98.56) | WP (secondary) | Y(s) (secondary; primary standard not opened) |
| 6061-T6 heat treatment | solution treatment 532 C, quench, aging at 160 C; strengthened by fine Mg2Si | F99 p. 13 | Y |
| 6061 density | 2.70 g/cm3 (WP citing ASM Handbook Vol. 2, 1990) | WP | Y(s) |
| 6061 melting | WP: 585 C (no citation); search snippet of an ASM-derived sheet: solidus 582 C | WP; search snippet | Y(s) |
| 6061-T6 thermal conductivity | NIST cryogenic fit (valid 1-300 K, fit error 0.5 %): log10 k = sum a_i (log10 T)^i with a..i = 0.07918, 1.0957, -0.07277, 0.08084, 0.02803, -0.09464, 0.04179, -0.00571, 0 -> evaluated here: k(293 K) = 154.3, k(300 K) = 155.3 W/(m K). (Typical AA/ASM value 167 W/(m K) at 25 C seen only in a search snippet; WP says ~152 W/(m K)) | NIST page | Y (fit) / derived (evaluation) / Y(s) (167) |
| 6061-T6 Young's modulus | NIST fit E = 77.71221 + 1.030646e-2 T - 2.9241e-4 T^2 + 8.9936e-7 T^3 - 1.0709e-9 T^4 GPa (2-295 K) | NIST page | Y |
| 6061-T6 elevated-temperature strength (150-200 C) | not found in an opened source | -- | N |
| 5052, 1100, AlFeNi properties | not found in an opened source (only: 5052 = Al-2.5 % Mg (F99 p. 11); AG3NE (BR2) ~ AA5754 and AlFeNi (RHF) used as cladding in the E-FUTURE test, Kim et al. 2020) | F99; Source A of Sec. 1 | partial Y |
| Al displacement energy | about 25 eV | F99 p. 24-25 | Y |
| Al (n,p) and (n,alpha) production | ~3 mb and ~0.5 mb for E > 0.1 MeV; at 5.7e17 n/(m2 s) (E > 0.1 MeV) -> ~5 appm H and ~1 appm He per EFPY | F99 p. 25 | Y |
| Si transmutation reaction | Al-27(n,gamma)Al-28 -> Si-28 + beta-; production cross section "230 mb for neutrons with energy 0.025 eV (2200 m/s), and larger at lower energies" | F99 p. 25 (also p. 11) | Y |
| Si per thermal fluence (derived) | atom fraction Si = sigma x Phi_th = 0.23e-24 cm2 x Phi_th -> 0.23 at. % per 1e22 n/cm2 (= 1e26 n/m2) thermal (2200 m/s equivalent); derived here from Farrell's 230 mb, ignoring burn-up and spectrum averaging | derived | derived |
| Si production example | "about 0.7 % Si will be generated per EFPY in the cold source vessel" (HFIR cold source) | F99 p. 26 | Y |
| Si precipitation | Si almost insoluble in Al below about 200 C; in pure Al forms elemental Si precipitates; in aged 6xxx (no free Mg) elemental Si coexists with Mg2Si; in 5xxx free Mg + Si -> Mg2Si | F99 p. 26 | Y |
| hardening scales with thermal fluence | at room temperature and above "the degree of hardening often scales better with thermal neutron fluence (i.e. with transmutation-produced silicon) than with fast neutron fluence" | F99 p. 27 | Y |
| spectral effect | finer Si precipitates (more hardening per unit Si) for softer spectrum (larger thermal/fast flux ratio, fast = E > 0.1 MeV) | F99 p. 12, 27; F94 | Y |
| HFIR vs HFBR data | HFIR flux-trap specimens: Phi_th/Phi_f 1.7-2.5; HFBR components: 0.5-20. 6061-T6 tensile strength rises from ~300-310 MPa (unirradiated) to ~500 MPa (HFIR, ratio 1-3) and up to ~700 MPa (HFBR, ratio ~20) at thermal fluence ~1e27 n/m2 (read from Fig. 2, approximate). Curves merge with unirradiated strength below thermal fluence 1e25 n/m2 and fast fluence 1e24 n/m2, "where the transmutation-produced silicon levels are less than about 0.02 %" | F94 pp. 2-3, Figs. 1-2 | Y (text); figure values approximate |
| HFIR/HFBR irradiation temperatures | HFBR coolant 55 C in / 65 C out; HFIR 44 C in / 67 C out | F94 p. 2 | Y |
| 6061-T6 in service | HFIR HB-4 beam tube (6061-T6): ~16 full-power years, thermal fluence ~3e27 n/m2 at thermal/fast ratio 14, no cracking or corrosion; other HFIR components at thermal fluence >= 1.3e27 n/m2 retained ~5 % room-temperature elongation; 6061-T6 has withstood > 1.3e27 n/m2 in HFBR and HFIR at ratios 0.6-21 | F99 p. 12 | Y |
| 5xxx alloys | AG3NET (3 % Mg, like 5052) beam tubes at RHF Saclay replaced at 5-6 y intervals (corrosion, craze cracking, nil ductility) at thermal fluence 8-9e26 n/m2; HFR Petten core box (5154-type, 3.5-3.9 % Mg): elongation at 293 K 4 % at 4.5e26 n/m2 and < 2 % at 5.5e26 n/m2; Mg depletion of 5052-O estimated at ~5.4e26 n/m2 thermal | F99 pp. 10-12 | Y |
| cryogenic irradiation | much larger hardening at 20-77 K; much is recovered on warming to room temperature; vacancy migration ~0.65 eV, SIA ~0.1 eV in Al | F99 pp. 27-28 | Y |
| Weeks et al. ASTM STP papers | J.R. Weeks, C.J. Czajkowski, P.R. Tichler, pp. 441-452 in Effects of Radiation on Materials: 14th Int. Symp. (Vol. II), ASTM STP 1046 (1990); J.R. Weeks, C.J. Czajkowski, K. Farrell, pp. 1168-1182 in Effects of Radiation on Materials: 16th Int. Symp. (Vol. II), ASTM STP 1175 (1993); K. Farrell, R.T. King, pp. 440-449 in Effects of Radiation on Structural Materials, ASTM STP 683 (1979) | F94 reference list (p. 6) | Y (bibliographic, as cited) |
| Farrell review | K. Farrell, "Performance of aluminum in research reactors", in R.J.M. Konings (ed.), Comprehensive Nuclear Materials, Elsevier, 2012, vol. 5, pp. 143-175, DOI 10.1016/B978-0-08-056033-5.00113-0; 2nd edition (2020) reprint pp. 307-333, DOI 10.1016/B978-0-08-102865-0.00110-2 | Crossref | Y (bibliographic; content not opened) |
| Other open ORNL report (not text-readable) | K. Farrell, "Assessment of aluminum structural materials for service within the ANS reflector vessel", ORNL/TM-13049, Aug 1995, OSTI ID 201578 (scanned, no text layer; not read) | OSTI API | Y(s) |

---

## 4. Dispersion fuel (UAlx-Al, U3Si2-Al)

### Sources read
- [N1313] U.S. Nuclear Regulatory Commission, Office of Nuclear Reactor Regulation, "Safety Evaluation Report related to the Evaluation of Low-Enriched Uranium Silicide-Aluminum Dispersion Fuel for Use in Non-Power Reactors", NUREG-1313, July 1988 (TI88 015541). OSTI ID 6830338. URL opened: https://www.osti.gov/servlets/purl/6830338 (scan with OCR text). Page numbers = printed NUREG page. Appendix A of NUREG-1313 is the ANL report by Snelgrove, Domagala, Hofman, Wiencek (below).
- [TM11] J.L. Snelgrove, R.F. Domagala, G.L. Hofman, T.C. Wiencek, "The use of U3Si2 dispersed in aluminum in plate-type fuel elements for research and test reactors", ANL/RERTR/TM-11, Argonne National Laboratory, 1987 (DE88 003714). OSTI ID 5688807. URL opened: https://www.osti.gov/servlets/purl/5688807 (bibliographic check + U-Si densities).
- [MS] J.E. Matos, J.L. Snelgrove (ANL RERTR Program), "Selected thermal properties and uranium density relations for alloy, aluminide, oxide, and silicide fuels", Appendix I-1.1 of IAEA-TECDOC-643 "Research reactor core conversion guidebook, Volume 4: Fuels (Appendices I-K)", IAEA, Vienna, 1992. Copy opened: https://web.archive.org/web/20161221220153/http://www.rertr.anl.gov/FuelProperty/FuelProp.pdf (original URL http://www.rertr.anl.gov/FuelProperty/FuelProp.pdf; 6 pp. extract).

| quantity | value | source / location | status |
|---|---|---|---|
| NRC conclusion | U3Si2-Al plate fuel acceptable "with uranium densities up to 4.8 g/cm3" | N1313 summary p. iii / p. 1 area, and p. 9 ("The U3Si2 dispersion in aluminum, with uranium densities up to 4.8 g/cm3") | Y |
| Fuel particle swelling rates | linear with fission density: U3Si2 6.2 % and UAlx 6.0 % per 1e27 fissions/m3 of fuel particle (UAlx value from Beeston et al. 1980); USi similar (Appendix A gives 6.0 % for USi, UAlx and 6.2 % for U3Si2 in its Fig. 9 text, OCR partly garbled) | N1313 Sec. 3.3.1, p. 7; App. A p. ~35 | Y |
| U3Si breakaway | unstable (breakaway swelling) above about 4e27 fissions/m3 of particle (App. A: ~4.5e27 f/m3, ~65 % U-235 burnup for LEU) | N1313 p. 7; App. A | Y |
| Meat swelling prediction | "The fuel core swelling of U3Si2 and UAlx dispersion fuels can be reliably predicted for a given fission density from the above fuel particle swelling rates, the fuel volume fraction, and the as-fabricated porosity" | N1313 p. 7 | Y |
| Fission-gas bubbles | stable swelling of U3Si2 attributed to small gas bubbles (0.4 to 0.8 um) that remain small and independent even at high burnup; bubble agglomeration causes unstable swelling in U3Si | N1313 p. 7 | Y |
| Blister threshold, U3Si2 plates | 788 to 848 K; not significantly affected by burnup or fuel volume loading (Stahl 1982); "similar to that in UAlx fuels (Beeston, 1980)" | N1313 Sec. 3.3.2, p. 7 | Y |
| Blister test detail (App. A) | U3Si2 (and U3Si) miniplates blistered at 515-530 C, except very highly loaded U3Si miniplates at the breakaway threshold, which blistered at 450-475 C; 13 plates from full-sized elements blistered at 550-575 C; insensitive to burnup and loading; "at least as high as those measured for highly enriched UAlx and U3O8 dispersion fuels" | N1313 App. A, Sec. 5.2.3, p. 43 | Y |
| Fission product release (aluminium-matrix dispersions) | first release associated with the blister threshold; major release at melting of the aluminium; another at the fuel-matrix reaction temperature. Expected for U3Si2: initial release at blister threshold ~800 K, much larger release at cladding solidus (about 855 K). For UAlx miniplates (ORNL-KURRI): first significant gas release when the plate blistered, another at about the cladding solidus, a third at about the UAl4-Al eutectic | N1313 Sec. 3.3.3 pp. 7-8; App. A Sec. 5.2.4 p. 43 | Y |
| Burnup reached in qualification (ORR, 30 MW) | heat flux up to 1.4 MW/m2; burnups up to 98 % of U-235; loadings up to ~50 vol %; no leakage, excessive swelling, warping or blistering. Full-size elements: 3 to normal ORR burnup, 3 to average ~80 %, peak ~98 %; SILOE element average 54 %; thickness changes up to 112 um at ~98 % burnup | N1313 Sec. 3.3 p. 7; App. B | Y (facts of the test programme, not limits) |
| Max fission density in LEU U3O8 | 3.6e27 f/m3 | N1313 App. A (Fig. 9 text) | Y |
| UAlx in earlier fuels | U-Al alloy (UAl3 and UAl4 precipitates in Al) and powder-metallurgy UAlx = "a combination of UAl2, UAl3, UAl4, and Al phases"; in 1978 densest UAlx fuel ~1.7 Mg U/m3 (~37 vol % UAlx) | TM11 p. 1-2 (also N1313 App. A) | Y |
| U-Si densities | stoichiometric U3Si 15.4 and U3Si2 12.2 Mg/m3 (least-squares fit), USi 10.86 Mg/m3 | TM11 Sec. 2 (p. ~6) | Y (digits from text: "12.2 and 15.4 Mg/m3 for ... U3Si2 and U3Si") |
| UAl2 | density 8.1 g/cm3; uranium weight fraction in compound W_U^D 0.813; melting point 1590 C | MS Table 1 (p. 4) | Y |
| UAl3 | 6.8 g/cm3; W_U^D 0.744; melting 1350 C | MS Table 1 | Y |
| UAl4 | 6.1 g/cm3 theoretical (W 0.685); 5.7 +/- 0.3 g/cm3 measured (W 0.640); decomposes/melts 730 C (column as printed); defect structure, stoichiometrically UAl4.9 (U0.9Al4) | MS Table 1 and footnote | Y |
| "UAlx" composition in finished plates | typical UAlx powder ~6 wt % UAl2, 61 wt % UAl3, 31 wt % UAl4 (ATR powder; Table 2: 63 % UAl3, 31 % UAl4); during rolling/annealing UAl2 -> UAl3, some UAl3 -> UAl4; assumed meat UAlx = 60 wt % UAl3 + 40 wt % UAl4 -> rho(UAlx) = 0.6(6.8) + 0.4(5.7) = 6.4 g/cm3, x ~ 3.8, W_U^D ~ 0.70 | MS Sec. 4.0-4.1 (p. 7) | Y |
| Uranium density relations | rho_U = (1 - P) W_U / (1/rho_Al - a W_U), a = (1/W_U^D)(1/rho_Al - 1/rho_D) (see note below the table); rho_Al = 2.7 g/cm3; rho_U = W_U^D rho_D V_f^D. For UAlx (60/40): a = 0.306, rho_U = (1 - P) W_U/(0.370 - 0.306 W_U), rho_U = 4.5 V_f(UAlx); typical porosity 7 vol % "commonly used" | MS Eqs. (1)-(3), Sec. 4.1 | Y (Eq. (2) OCR garbled; a values printed: UAl3 0.300, UAl4 0.305, UAlx 0.306) |
| Specific heats | Cp,Al = 0.892 + 0.00046 T J/(g K) (T in C); Cp,UAl3 = 0.329 + 0.00021 T; Cp,UAl4 = 0.473 + 0.00024 T (20-600 C, Kopp's law estimates); Cp,UAlx = 0.387 + 0.00022 T; Cp,UAlx-Al = 0.892 + 0.00046 T - W_U(0.722 + 0.00034 T) J/(g K) | MS Eqs. (4)-(6), Sec. 4.2 | Y |
| U-Al alloy meat conductivity | K = 2.17 - 2.76 W_U (W/cm K), as-cast | MS Sec. 3.3 | Y |
| Plate conductivity rule | t_plate/K_plate = t_meat/K_meat + 2 t_clad/K_clad; 1100 Al cladding K = 2.22 W/(cm K); example 21 wt % U alloy meat 0.51 mm + 1100 cladding 0.38 mm -> plate 1.92 W/(cm K) | MS Eq. (7), p. 6 | Y (same plate geometry as the book's benchmark) |
| Kim/Hofman UAlx meat-swelling correlation (e.g. RERTR proceedings) | not opened | -- | N |

Note on the "a" formula: from the derivation printed in MS, 1/rho_m = (1/(1-P))[...]; the clean form is a = (1/W_U^D)(1/rho_Al - 1/rho_D). Check: UAl3: (1/0.744)(0.3704 - 0.1471) = 0.300 (matches printed 0.300); UAlx: (1/0.70)(0.3704 - 0.1563) = 0.306 (matches). Status: derived check, consistent with the printed numbers.

---

## 5. Beryllium reflectors

### Sources read
- [HFIR09] D. Chandler, R.T. Primm III, G.I. Maldonado, "Reactivity accountability attributed to beryllium reflector poisons in the High Flux Isotope Reactor", ORNL/TM-2009/188, Oak Ridge National Laboratory, December 2009 (OSTI ID 970898). URL opened: https://info.ornl.gov/sites/publications/files/Pub20913.pdf (text layer read; reaction-chain equations partly garbled in extraction). Page = printed report page.
- [MARIA99] T. Kulikowska, K. Andrzejewski, M.M. Bretscher, "He-3 and Li-6 poisoning of the MARIA reactor beryllium matrix", Raport IAE-40/A, Institute of Atomic Energy, Otwock-Swierk, 1999 (with Argonne National Laboratory). Original URL http://www.rertr.anl.gov/METHODS/TKulikowska.PDF; copy opened: https://web.archive.org/web/2016/http://www.rertr.anl.gov/METHODS/TKulikowska.PDF
- Not opened (OSTI landing pages returned 404 to script): "Reactivity effect of beryllium reflector poison in the ATR" (OSTI 5980889); "Nuclear transmutations in HFIR's beryllium reflector and their impact on reactor operation and reflector disposal" (OSTI 1042793); "Impact of photo neutrons on reactivity worth of 3He in a reactor with beryllium reflector" (OSTI 22039575; search snippet: photoneutrons raise the He-3 worth by about 20 % in BR2 and a generic model) -- all Y(s). The SCK-CEN BR2 paper by Kalcheva/Koonen was not located (N).

| quantity | value | source / location | status |
|---|---|---|---|
| Reaction chain | Be-9(n,alpha)He-6; He-6 -> Li-6 + beta- (T1/2 0.8 s); Li-6(n,t)He-4; H-3 -> He-3 + beta- (T1/2 12.33 y); He-3(n,p)H-3 | MARIA99 Eq. (1), p. 2; HFIR09 p. 2 | Y |
| Be-9(n,alpha) threshold | "threshold energy of about 0.7 MeV" (MARIA99); Be irradiated by neutrons 0.7-20 MeV undergoes (n,alpha) and (n,2n) (MARIA99); HFIR09: (n,alpha) and (n,2n) above ~1 MeV | MARIA99 p. 1-2; HFIR09 p. 2 | Y |
| Thermal cross sections (as printed by HFIR09) | Li-6(n,t) 950 b (thermal); He-3(n,p) 5327 b (thermal) (ENDF/B-VII, 300 K) | HFIR09 p. 2, reaction list | Y (Be-9 reaction cross-section values in the same list are garbled: N) |
| Tritium decay constant | 1.78e-9 s^-1 (MARIA99); 0.000154 d^-1 (HFIR09) | MARIA99 p. 2; HFIR09 p. 5 | Y |
| He-3 build-up in shutdown | He-3 is stable; during an outage there is no destruction, so He-3 grows from tritium decay; HFIR startup reactivity after long outages was mispredicted; HFIR rule: if estimated and actual critical control positions differ by more than $1.55, shut down and evaluate (HFIR fact) | HFIR09 Abstract p. vii | Y |
| HFIR reactivity vs outage (SCALE) | relative to BOC-21 reference (k 1.11415 +/- 0.00012): Delta k/k = -0.425 % after 96 d, -0.919 % after 192 d, -1.689 % after 384 d, -2.693 % after 730 d outage (-$3.54 with beta_eff 0.0076); small positive values for 3-12 d (other short-lived effects) | HFIR09 Table 3, p. 20 | Y (column alignment of the k column garbled; the Delta-k/k column read) |
| HFIR old rule | Delta-R = 0.0047 in per day of decay (old ESCCEP procedure) | HFIR09 p. 4 | Y |
| HFIR cycle 408 incident | 484-day outage (Dec 2005-May 2007); startup discrepancy exceeded $1.55, reactor shut down; He-3 poison estimate revised | HFIR09 Sec. 1.4 p. 4-5 | Y |
| HFIR Be replacement practice | removable Be reflector (r 24.45-30.25 cm) typically replaced after ~40 full-power cycles; semi-permanent (30.32-33.02 cm) after ~80 cycles; permanent (33.34-54.61 cm) after ~135 cycles; reflector ~30.5 cm thick; HFIR 85 MW, 23-27 d cycles | HFIR09 Sec. 2.1.2.4 p. 11 and p. 1 | Y |
| Reason for replacement | "Beryllium reflectors must be changed out periodically due to the internal stresses that are caused by swelling"; helium and tritium accumulation produces swelling that limits Be block lifetime | HFIR09 p. 2; MARIA99 p. 1 | Y |
| Be density, atomic mass | 1.85 g/cm3; 9.012182 u | HFIR09 p. 2 (citing its ref. 4) | Y |
| MARIA Be number density | N_Be = 0.11668 atoms/(b cm) | MARIA99 p. 3 | Y |
| Li-6 saturation and He-3 shutdown growth | Li-6 saturates in ~200 days; in a 700-day shutdown He-3 rises ~40x (model case) ; after 7 years of MARIA shutdown He-3 rose by more than two orders of magnitude to ~4e-6 atoms/(b cm) | MARIA99 p. 3-4, Table 10, Sec. 5.2 | Y |
| Be burn-up | 1973-85 MARIA operation reduced Be-9 by 0.11 %, of which 0.03 % via (n,alpha); Be (n,alpha) reaction rate per atom "in the reflector usually does not exceed 1e-13" s^-1, ~1e-12 in MARIA lattice | MARIA99 p. 3 | Y |
| Asymptotic solution | N_L,sat = (RR)_Be N_Be/(RR)_L; for long operation N_T and N_He grow linearly in time | MARIA99 Eq. (7a)-(7b) | Y |
| MARIA reactivity effect | calculations with effective He-3 1.0e-6 and Li-6 1.9e-6 atoms/(b cm) reproduced measured excess reactivity (~2.5-3.3 $; beta_eff 7.25e-3), whereas He-3 = 4e-7 gave ~8.5-9.4 $ -> about 6 $ sensitivity; moving blocks from internal to external positions can change calculated reactivity by ~6 % | MARIA99 Tables 19-20 and Conclusions | Y |
| Be swelling correlation (Delta V/V per fluence) | not found in an opened source | -- | N |
| BR2 / ATR / MURR replacement fluences | not found in an opened source | -- | N |
| Be thermal conductivity, melting point | see Sec. 9 / not yet found | -- | N |

### 5b. Beryllium swelling and replacement criteria (added)
- [SAFARI] M. Belal, W.J. Strydom (printed "Styrdom"), "The status of the beryllium reflector in the SAFARI-1 research reactor", paper B12 in IAEA conference proceedings CD STI/PUB/1575 (Research Reactors: Safe Management and Effective Utilization, Rabat, 2011 -- proceedings title/year from the IAEA URL series, Y(s)). URL opened: https://www-pub.iaea.org/MTCD/Publications/PDF/P1575_CD_web/datasets/papers/B12%20Belal.pdf
- [CHAKIN] V. Chakin, A. Fedorov, R. Gaisin, M. Zmitko, "Swelling of highly neutron irradiated beryllium and titanium beryllide", J. Nucl. Eng. 3 (2022) 398-408, DOI 10.3390/jne3040026 (open access). URL opened: https://publikationen.bibliothek.kit.edu/1000153844/149830928

| quantity | value | source / location | status |
|---|---|---|---|
| Linear swelling, Be, T < 75 C | Delta L/L = 0.00185 x (Phi t), Phi t = fast fluence in units of 1e22 n/cm2 (E > 1 MeV); valid for fluences < 6.4e22 n/cm2; above that "accelerated swelling" (cites Koonen [4] and Beeston [9]) | SAFARI Sec. 3, p. 3 | Y |
| Implied volumetric swelling (derived) | Delta V/V ~ 3 x 0.00185 = 0.56 % per 1e22 n/cm2 (E > 1 MeV), isotropic assumption | derived | derived |
| Helium production | "approximately 22 cm3 (STP) per cm3 of beryllium per 1e22 cm-2 (En > 1 MeV)" (citing Beeston, Nucl. Eng. Des. 14 (1970) 445) | SAFARI p. 1 | Y |
| Replacement practice (as reported) | Petten (HFR) replaced reflectors after a fast fluence of approximately 5e22 cm-2 (decision based on operational experience such as handling problems); BR2 adopted an upper limit of 6.4e22 cm-2 for future replacements (Koonen, IAEA-SM-310/68); MURR based replacement on accumulated MWd before first observed cracks | SAFARI p. 1-2 | Y (facts as reported) |
| Ductility | fluences of 1e20 cm-2 reduce ductility at irradiation temperatures < 100 C (Beeston); Be irradiated to 1e21 cm-2 and tested below 100 C shows increased yield strength and nil ductility (Stonehouse 1986) | SAFARI p. 2 | Y |
| SAFARI experience | calculated swell up to 0.4 mm; measured swell-bow of the most exposed element (H8) max 9.8 mm -- bowing dominates dimensional change; tritium leakage from cracked elements as a safety concern | SAFARI Figs. 1, 5; abstract | Y |
| Goltsev low-temperature swelling | S = 8.2e-25 x F, F = fast fluence (E > 0.85 MeV) in cm-2; based on irradiation at 60 C; gas atoms "practically immobile" at low temperature (units of S not stated in the extract; 8.2e-25 x 1e22 = 0.0082, i.e. 0.82 % if S is a fraction -- consistent in magnitude with SAFARI's 0.56 %) | CHAKIN Eq. (1), p. 398-399 | Y (formula) / unit interpretation N |
| Measured swelling | HE-56 Be irradiated at 70 C: 2-3 % at 7.7e22 cm-2 (E > 1 MeV); at 200 C 2.4-3.4 % at 6.5e22; VHP-400 at 420 C 3-5 % at 8e22; at 430-750 C and 1.82e22 cm-2 swelling of Be ~50 % (Be-7Ti 2.7 %) | CHAKIN Conclusions p. 407 and abstract | Y |
| Other references (as cited by SAFARI) | J.M. Beeston, "Beryllium metal as a neutron moderator and reflector material", Nucl. Eng. Des. 14 (1970) 445; J.M. Beeston, "Mechanical properties of irradiated beryllium", J. Nucl. Mater. 195 (1992) 102; L. Sannen, "Helium content and induced swelling of neutron irradiated beryllium", Fusion Eng. Des. 29 (1994) 470; E. Koonen, "Experience gained from the BR2 beryllium matrix replacement and second matrix surveillance programme", IAEA-SM-310/68; J.L. Durney, D.W. Croucher, "Replacement of core components in the Advanced Test Reactor", IAEA-SM-310/21; K. Andrzejewski et al., "Beryllium poisoning in the Maria reactor", RERTR meeting, Budapest, 1999 | SAFARI reference list | Y (bibliographic as cited) |

---

## 6. Stainless steels and helium from nickel

### Sources read
- [PM2012] B. Pritychenko, S.F. Mughabghab, "Neutron thermal cross sections, Westcott factors, resonance integrals, Maxwellian averaged cross sections and astrophysical reaction rates calculated from the ENDF/B-VII.1, JEFF-3.1.2, JENDL-4.0, ROSFOND-2010, CENDL-3.1 and EAF-2010 evaluated data libraries", Nuclear Data Sheets 113 (2012) 3120-3144; arXiv:1208.2879. URL opened: https://ar5iv.labs.arxiv.org/html/1208.2879 (Table IV, thermal capture; columns ENDF/B, JEFF, JENDL, ROSFOND, CENDL, EAF, Atlas, Standards; the Atlas column = S.F. Mughabghab, Atlas of Neutron Resonances, 2006, with its uncertainty).
- [NIST-SS] NIST Cryogenic Technologies Group, "Material properties: 304 stainless", https://trc.nist.gov/cryogenics/materials/304Stainless/304Stainless_rev.htm (opened).

| quantity | value | source / location | status |
|---|---|---|---|
| Ni-58 thermal capture (2200 m/s) | Atlas 4.37 +/- 0.10 b; ENDF/B-VII.1 4.227 b (other libraries 4.62 b) | PM2012 Table IV | Y |
| Ni-59 thermal capture (n,gamma) | Atlas 77.7 +/- 4.1 b; ENDF/B-VII.1 80.77 b (row as extracted: 80.77, 80.77, 75.60, 80.77, 80.82, then Atlas 77.70 +/- 4.10; one library column empty) | PM2012 Table IV | Y (Atlas value certain; library column mapping as extracted) |
| Ni-59 (n,alpha) thermal | measurements disagree: 13.7 +/- 1.2 b at 2200 m/s (Eiland & Kirouac 1974, Nucl. Sci. Eng.) vs 18.0 +/- 1.6 b (Werner & Santry 1975); Kirouac 1971 Hauser-Feshbach calculation ~30 b; "11 b required to produce the helium concentration observed by Weitman et al." | ANS NSE abstracts seen in search snippets (ans.org articles 22382, 21291, 26626) | Y(s) |
| Ni-59 total thermal absorption (~90 b) | not verified from one evaluated source (sum of the above gives ~90-96 b) | -- | N |
| Ni-59 half-life | already in data/nuclear.d/ch24.yml (7.6e4 +/- 0.5e4 a, ENSDF via LiveChart) | -- | (done by writer) |
| Al-27 thermal capture (cross-check of Farrell's 230 mb) | Atlas 0.231 +/- 0.003 b; ENDF/B-VII.1 0.2335 b | PM2012 Table IV | Y |
| B-10 thermal capture (n,gamma only, not (n,alpha)) | Atlas 0.305 +/- 0.016 b (the 3840 b (n,alpha) is not a "capture" entry in Table IV) | PM2012 Table IV | Y (not the He-producing channel) |
| Be-9 thermal capture | Atlas 8.49 +/- 0.34 mb | PM2012 Table IV | Y |
| 304 SS thermal conductivity | NIST fit (1-300 K, 2 % error): log10 k = sum a_i (log10 T)^i, a..i = -1.4087, 1.3982, 0.2543, -0.6260, 0.2334, 0.4256, -0.4658, 0.1650, -0.0199 -> evaluated here k(293 K) = 15.1, k(300 K) = 15.3 W/(m K) | NIST-SS page | Y (fit) / derived (values) |
| 304 SS Young's modulus | NIST fit 57-293 K: E = 210.0593 + 0.1534883 T - 1.61739e-3 T^2 + 5.11706e-6 T^3 - 6.1546e-9 T^4 GPa | NIST-SS page | Y |
| 304/304L/316/316L composition, density, yield strength | not verified from an open primary source (ASTM A240/A276 paywalled; MatWeb blocked) | -- | N |
| Low-temperature irradiation hardening of austenitic steels (concept) | not read in an open review in this session | -- | N |

---

## 7. Irradiation of concrete

| quantity | value | source / location | status |
|---|---|---|---|
| Field et al. Part I (bibliographic) | K.G. Field, I. Remec, Y. Le Pape, "Radiation effects in concrete for nuclear power plants - Part I: Quantification of radiation exposure and radiation effects", Nucl. Eng. Des. 282 (2015) 126-143, DOI 10.1016/j.nucengdes.2014.10.003 (Crossref; OSTI IDs 1245309, 1185455, no full text) | Crossref, OSTI API | Y (bibliographic) |
| Part II | Y. Le Pape, K.G. Field, I. Remec, "Radiation effects in concrete for nuclear power plants, Part II: Perspective from micromechanical modeling", Nucl. Eng. Des. 282 (2015) 144-157, DOI 10.1016/j.nucengdes.2014.10.014 | Crossref | Y (bibliographic) |
| Field et al. findings (quoted verbatim in an open ORNL report) | "Concrete irradiated with neutrons exhibited a marked decrease in compressive strength at fluence levels above 1.0 x 10^19 n.cm-2 with lower bounds at 50% of the reference concrete strength"; tensile strength loss at similar fluences, up to 75 %; elastic modulus decreases significantly above 1.0e19 n/cm2 (some data at high temperature); radiation-induced volumetric expansion (RIVE) of aggregates "a first-order mechanism"; siliceous aggregates highest risk. Database: 307 compressive, 62 tensile, 138 modulus, 114 expansion data | secondary: Y. Le Pape, T.M. Rosseel, "On-going international research program on irradiated concrete conducted by DOE, EPRI and Japan research institutions: roadmap, achievements, and path forward", ORNL/LTR-2015/82, October 2015, https://info.ornl.gov/sites/publications/files/Pub54590.pdf (opened), Sec. 2.4.1 p. 10 | Y (secondary quote of Field et al.) |
| Energy cut-off of the fluence | the ORNL letter report quotes fluences as E > 0.1 MeV in its LWR survey (e.g. concrete biological shield inner surface PWR 80 years: > 1.0e19 to < 7.0e19 n/cm2, E > 0.1 MeV); "All mechanical properties shows a trend to decrease for fluence beyond 10^19 n.cm-2 at varied energy cut-offs" | ORNL/LTR-2015/82 pp. 1, 7 | Y |
| Flux attenuation in ordinary concrete | "about one order of magnitude per ~12 to 15 cm" | ORNL/LTR-2015/82 p. 7 | Y |
| Origin of the 1e19 value | H. Hilsdorf, J. Kropp, H. Koch, "The effects of nuclear radiation on the mechanical properties of concrete", ACI Special Publication SP-55 (1978) 223-254 (as cited, ref. [20]) | ORNL/LTR-2015/82 reference list | Y (bibliographic as cited) |
| Gamma dose threshold (~1e8-2e8 Gy / 1e10 rad) | not found in an opened source | -- | N |
| NUREG/CR-7171 | K. William, Y. Xi, D. Naus, "A Review of the Effects of Radiation on Microstructure and Properties of Concretes Used in Nuclear Power Plants", NUREG/CR-7171 (ORNL/TM-2013/263), US NRC, November 2013 (manuscript completed August 2013); ADAMS ML13325B077. nrc.gov PDF returned 403 to the script | search snippet of nrc.gov landing page | Y(s) (bibliographic); values N |
| ACI 349 edition | ACI CODE-349-23, "Nuclear Safety-Related Concrete Structures - Code Requirements and Commentary" (first printing October 2024; preview https://concrete.org/Portals/0/Files/PDF/Previews/349-23_preview.pdf); previous ACI 349-13 (thermal-effects Appendix E); companion ACI PRC-349.1-24 | search snippets | Y(s) (existence/edition only; no limit values copied) |

---

## 8. General references (bibliographic data verified via Crossref or OSTI)

| reference | data | how verified | status |
|---|---|---|---|
| Was | G.S. Was, Fundamentals of Radiation Materials Science: Metals and Alloys, 2nd ed., Springer New York, 2017, DOI 10.1007/978-1-4939-3438-6, ISBN 978-1-4939-3436-2 (print), 978-1-4939-3438-6 (e-book) | Crossref | Y |
| Zinkle & Was | S.J. Zinkle, G.S. Was, "Materials challenges in nuclear energy", Acta Materialia 61 (2013) 735-758, DOI 10.1016/j.actamat.2012.11.004 | Crossref | Y |
| Olander | D.R. Olander, Fundamental Aspects of Nuclear Reactor Fuel Elements, TID-26711-P1, ERDA Technical Information Center, 1976, OSTI ID 7343826, DOI 10.2172/7343826 (full text at https://www.osti.gov/servlets/purl/7343826); solutions volume TID-26711-P2, OSTI 7290222 | OSTI API | Y (bibliographic) |
| Konings CNM 1st ed. | R.J.M. Konings (ed.), Comprehensive Nuclear Materials, Elsevier, 2012 (ISBN 978-0-08-056033-5; preface dated 2011 in Crossref with T.R. Allen, R. Stoller, S. Yamanaka) | Crossref | Y |
| CNM 2nd ed. | R.J.M. Konings, R.E. Stoller (eds.), Comprehensive Nuclear Materials, 2nd ed., Elsevier, 2020 (ISBN 978-0-08-102866-7) | Crossref (preface DOI 10.1016/B978-0-08-102865-0.09005-1) | Y |
| Farrell chapter | see Sec. 3 (vol. 5 pp. 143-175 in 2012; pp. 307-333 in 2020) | Crossref | Y |
| Stoller chapter | R.E. Stoller, "Primary radiation damage formation", in Comprehensive Nuclear Materials vol. 1 (ed. Konings), pp. 293-332, Elsevier 2012 (as cited by Nordlund 2018 ref. 14) | Nordlund 2018 | Y (as cited) |
| IAEA SSG-10 Rev. 1 | IAEA Safety Standards Series No. SSG-10 (Rev. 1), "Ageing Management for Research Reactors", IAEA, Vienna, 2023 (STI/PUB/2050, ISBN 978-92-0-103023-8); supersedes SSG-10 (2010) | project file research/source-register.md row (status there: Y(s)); not re-opened here (iaea.org blocks scripts) | Y(s) |
| IAEA-TECDOC-643 Vol. 4 | "Research reactor core conversion guidebook, Volume 4: Fuels (Appendices I-K)", IAEA, Vienna, 1992 -- Appendix I-1.1 by Matos & Snelgrove read (Sec. 4) | cover page of the extract | Y |

---

## 9. Extra items (requested after Sections 1-3)

| item | value | source / location | status |
|---|---|---|---|
| (a) Poisson's ratio, 6061-T6 | 0.33 | P.H. Mott, C.M. Roland, "Limits to Poisson's ratio in isotropic materials", arXiv:0909.4697 (2009), materials table ("Aluminum 6061-T6 0.33", their ref. 22 = W.D. Zhu, B.H. Emory, J. Sound Vib. 287 (2005) 637). URL opened: https://arxiv.org/pdf/0909.4697 . (MatWeb's 0.33 is labelled "estimated from trends" per a search snippet; one textbook appendix gives 0.35.) | Y (secondary table) |
| (b) Vacancy formation energy, Al | 0.62 +/- 0.01 eV (positron annihilation, with DFT 0.63 eV) -- from: "On the interaction of solute atoms with vacancies in diluted Al-alloys: A paradigmatic experimental and ab-initio study on indium and tin", Acta Materialia (2021) 117228, DOI 10.1016/j.actamat.2021.117228 (Crossref-verified title/DOI); older Al(100) positron-beam values 0.63 +/- 0.02 and 0.64 +/- 0.04 eV. Open copy at opendata.uni-halle.de blocked by a bot wall. | search snippet + Crossref | Y(s) |
| (b) Vacancy formation, Cu | 1.29 +/- 0.02 eV (positron angular correlation, 1975); 1.31 +/- 0.05 eV (Doppler broadening, OSTI 6236619, 1979); 1.35 eV from differential dilatometry (Glensk, Grabowski, Hickel, Neugebauer, "Breakdown of the Arrhenius law in describing vacancy formation energies...", Phys. Rev. X 4 (2014) 011018, DOI 10.1103/PhysRevX.4.011018, footnote 9; the paper says revised enthalpies "differ up to 20% from the previously accepted ones") | PRX abstract page opened (https://journals.aps.org/prx/abstract/10.1103/PhysRevX.4.011018) for 1.35 eV and the 20 % statement; others search snippets | Y (1.35, PRX statement) / Y(s) (others) |
| (b) Al vacancy migration (already in Sec. 3) | ~0.65 eV (SIA ~0.1 eV) | Farrell ORNL/TM-1999/208 p. 27 | Y |
| (b) Fe vacancy formation | not found | -- | N |
| (c) Al melting point | freezing point of aluminium = ITS-90 defining fixed point 660.323 C (933.473 K); pressure effect 7.0 mK per standard atmosphere | BIPM CCT, "Guide to the Realization of the ITS-90: Metal Fixed Points for Contact Thermometry" (2018), Table (line "Aluminium 660.323 7.0 1.6") and Sec. 3.3.6. URL opened: https://www.bipm.org/utils/common/pdf/ITS-90/Guide_ITS-90_2_4_MetalFixedPoints_2018.pdf | Y |
| (c) 6061 solidus | 582 C (ASM-derived sheet, search snippet); WP 585 C uncited (see Sec. 3) | -- | Y(s) |
| (c) Be, Fe, 304L melting points | not verified from an open primary source in this session (commonly Be 1287 C, Fe 1538 C -- unverified) | -- | N |
| (c) Cladding solidus in fuel context | "the solidus temperature of the cladding (about 855 K)" | NUREG-1313 p. 8 (Sec. 4) | Y |
| (d) Fast-neutron removal, water | element removal cross sections (fission neutrons, measured behind compounds): H 1.00 +/- 0.05 b, O 0.99 +/- 0.10 b (Be 1.07 +/- 0.06 b, C 0.81 +/- 0.05, Al 1.31 +/- 0.05, Fe 1.98 +/- 0.08, Ni 1.89 +/- 0.10 b); compounds: D2O 2.76 b (macroscopic 0.11 /cm as printed). Derived for H2O: sigma_R = 2(1.00) + 0.99 = 2.99 b; with N(H2O) = 0.0334e24 /cm3 -> Sigma_R = 0.100 /cm (vs the often-quoted 0.103 /cm) | M. Grotenhuis, "Lecture notes on reactor shielding", ANL-6000, Argonne National Laboratory, March 1959, Tables 4.2-4.3 (from G.T. Chapman, C.L. Storrs, "Effective neutron removal cross sections for shielding", AECD-3978 (ORNL-1843), 1955). URL opened: https://digital.library.unt.edu/ark:/67531/metadc1021062/m2/1/high_res_d/4256558.pdf | Y (element values; OCR clean) / derived (water) |
| (d) 0.103 /cm for water | "removal cross section of water ... 0.103 cm-1" | McMaster J. Eng. Phys. article "Simple experimental design for calculation of neutron removal cross sections" (search snippet only) | Y(s) |
| (e) Volume ratio boehmite/Al (Pilling-Bedworth type) | Griess: "for each mil of aluminum corroded, 2 mils of corrosion product would be formed" at boehmite density 3.02 g/cm3 (ORNL-3230; Sec. 1 Source C). Derived check: V(AlOOH)/V(Al) per Al atom = (59.99/3.02)/(26.98/2.70) = 19.86/9.99 = 1.99. (Anhydrous Al2O3 PBR ~1.28 is textbook lore -- not verified here.) | ORNL-3230 + derived | Y / derived |
| (f) Surface energy of Al | experimental (liquid-extrapolated average) 1.14 J/m2 (W.R. Tyson, W.A. Miller, Surf. Sci. 62 (1977) 267, as tabulated); DFT-PBE Al(111) 0.67, (100) 0.86, (110) 0.93 J/m2 | arXiv:0801.1077, "Surface energies, work functions, and surface relaxations of low index metallic surfaces from first-principles", table of surface energies (Al rows, Expt. column = Ref. [6] Tyson & Miller). URL opened: https://ar5iv.labs.arxiv.org/html/0801.1077 | Y (secondary table) |
| Al 1100 thermal conductivity (NIST fit) | log10 fit a..i = 23.39172, -148.5733, 422.1917, -653.6664, 607.0402, -346.152, 118.4276, -22.2781, 1.770187 (4-300 K, 2 %) -> evaluated 211.8 W/(m K) at 293-300 K; compare Matos & Snelgrove: 1100 Al cladding 2.22 W/(cm K) = 222 W/(m K) | https://trc.nist.gov/cryogenics/materials/1100%20Aluminum/1100%20Aluminum_rev.htm ; MS (Sec. 4) | Y (fit), derived (value) |
| Be (NIST cryogenic page) | no conductivity or density on the page; polycrystalline expansion fit (75-500 K) only | https://trc.nist.gov/cryogenics/materials/Beryllium/Beryllium_rev.htm | Y (nothing usable) |
| Be thermal conductivity, melting point | not verified | -- | N |
| (g) 304/304L composition (wt %) | 304L: C 0.03 max; Mn 2.00 max; P 0.045 max; S 0.030 max; Si 0.75 max; Cr 18.0-20.0; Ni 8.0-12.0; N 0.10 max; Fe balance (304: C 0.08 max, rest same). Covered by ASTM A240 | Cleveland-Cliffs, "304/304L Stainless Steel" product data bulletin (CLF_ProductData_304-304LSS_052021, May 2021), p. 2 composition table (column alignment garbled in text extraction; values ordered as the element list). URL opened: https://d1io3yog0oux5.cloudfront.net/_7ce3a04c09e74bf31ff5f89fc888db25/clevelandcliffs/db/1190/10510/file/CLF_ProductData_304-304LSS_052021.pdf | Y (manufacturer datasheet; not the ASTM table itself) |
| (g) 304L typical room-temperature strength | 304L: UTS 95 ksi (655 MPa), 0.2 % YS 40 ksi (276 MPa), elongation 55 %, HRB 82 (304: YS 42 ksi (290 MPa)); "Type 304L has slightly lower mechanical properties than Type 304". Elevated-T table (type not split): 0.2 % YS 159 MPa at 204 C, 134 MPa at 316 C | same bulletin, Tables 1-2, p. 2 | Y (typical, not minimum) |
| (g) 304/304L physical | density 0.29 lb/in3 (8.03 g/cm3); thermal conductivity 9.4 BTU/(h ft F) = 16.2 W/(m K) at 100 C, 12.4 (21.4) at 500 C; E = 193 GPa (tension); melting range 1399-1454 C; specific heat 0.50 kJ/(kg K) (0-100 C) | same bulletin, p. 3 | Y |
| (g) 316/316L composition (wt %) | 316L: C 0.03 max; Mn 2.00 max; P 0.045 max; S 0.03 max; Si 0.75 max; Cr 16.0-18.0; Ni 10.0-14.0; Mo 2.00-3.00; N 0.10 max; Fe balance. ASTM A240 | Cleveland-Cliffs, "316/316L Stainless Steel" bulletin (CLF_ProductData_316-316LSS_052021), composition table. URL opened: https://d1io3yog0oux5.cloudfront.net/_464c1f648dd1e0c96c45d68cdce1cf31/clevelandcliffs/db/1190/10513/file/CLF_ProductData_316-316LSS_052021.pdf | Y (column alignment garbled; values in element order) |
| (g) 316/316L physical, strength | density 8.03 g/cm3; melting range 1371-1399 C; conductivity 16.2 W/(m K) (100 C), 21.4 (500 C); typical RT: UTS 627 MPa, 0.2 % YS 290 MPa, elongation 55 % (table row not split by type) | same bulletin | Y |
| (h) Beryllium (structural grade S-200-F) | density 1.85 g/cm3 (min. bulk density 99.0 % of theoretical); elastic modulus 290 GPa; solidus 1287 C; specific heat 1.95 J/(g C); thermal conductivity 216 W/(m K) at 25 C; thermal expansion 11.3 ppm/C (25-100 C). Same values on the SR-200 sheet | Materion, "S-200-F, S-200-FC and S-200-FH Structural-Grade Beryllium" data sheet DS-HPP-610, 4.9.2024, "Typical Physical Properties". URL opened: https://hkvxni.files.cmp.optimizely.com/download/c2eca2d0f75e11ee9aa0f6c265376dea | Y (manufacturer typical values) |

