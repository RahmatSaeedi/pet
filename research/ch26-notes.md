# Chapter 26 research notes (access date 2026-12-02)

Chapter 26 adds no evaluated nuclear data. Every datum is read by name from the chapter that owns it.

## Where each input comes from
- Cross sections, Westcott g, resonance parameters, densities, atomic weights: Chapter 6 (`data/nuclear.d/ch06.yml`, `materials06`), natural-element cross sections from `neutron_xs.elements` (Sears 1992).
- Absorption of a body is built from ALL its absorbers (natural Te plus O; Cu-63 and Cu-65; Lu-176 carries > 99 % of the Lu pellet absorption).
- Trap and core fluxes: Chapter 10 hand-over (ANL benchmark BOL, tag b for phi2; the conversion to phi_th and every f are tag c).
- Cycle length 40.14 FPD, teaching outage 7 d, 7.749 cycles a: Chapter 14 `expected/l_hrr_cycle.txt`; the 7 d outage is tag c.
- Clinical demand: Chapter 5 (297 therapy doses a, 7.4 GBq, `receptor.therapy_activity_GBq`); I-131 and Cu-64 planning doses are teaching values (register A-504).
- Activity bases and unit masses: Chapter 25 hand-over keys (`*.basis.*`, delivery and EOB activities) and register `ch25.schedule` (A-487, tag c).
- TeO2 relative density 0.7, Al wall 1 mm and 1 bar He: Chapter 23 teaching geometry (A-505 holds the objectives, not specifications).

## Provenance decisions
- Lu-176 self-shielding comes from the energy-dependent lump integral on the trap spectrum, never from 1/v (D-060/D-061/D-260).
- Hand-over tags are authored per value (D-932a): phi2 of the trap centre, trap average and in-core are ANL BOL (tag b); everything else is tag c.
- The Chapter 25 weekly plan is A-487 (tag c, illustrative) and appears only as a labelled sensitivity input (D-926).
- Axial slot weights are computed from the closed form of the extrapolated cosine (H_ext 76 cm, Chapter 10), not typed.

## Open items (ledger only)
- U-050 (from Chapter 6): Lu-176 sigma0 differs 3.8 % and I0 18 % between Atlas and ENDF/B-VII.1; moves the Lu G by -2.7 % / +2.8 % for +-3.8 % in Sigma_a.
- U-244 (from Chapter 25): sigma(I-131) 80 b recalled; inherited by the I-131 capacity.
- U-250 Lu pellet outside the validity of the diffusion boundary condition; U-251 demand basis (ruled D-926); U-252 trap peaking three estimates (Ch 11 5.16, Ch 10 6.37 BOL / 6.756 fresh, ANL 5.78); U-253 no trap spectrum published, f = 40 teaching; U-254 resonance data only to 10 keV, none for Cu; U-255 no Mo-99 in the capacity table.
- Sources named in `_26-y-references.qmd` resolve in existing bib files (iaea_tecdoc233, pritychenko2012, brown2018endf, lamarsh2001, duderstadt1976); no new bib entry.
