# Data releases

Every change to `data/nuclear-data.yml` or `data/homayoun-register.yml` gets a
new release id, the date, what changed, and the results (worked examples,
figures, CDR sections) that depend on the changed values and must be re-run.
The SHA-256 of the register is printed in Appendix D by
`tools/gen_data_appendices.py`.

| Release | Date | Change | Dependent results re-run |
|---|---|---|---|
| ND-2026.1 | 2026-11-19 | First nuclear-data release (ENSDF via NuDat 3, AME2020, CIAAW 2024) | — (first use) |
| HR-2026.1 | 2026-11-19 | First register: HRR benchmark baseline, cyclotron, PET centre, products | — (first use) |
| HR-2026.2 | 2026-12-25 | Second edition of the text (Chapters 1–73 rewritten): exercise and workshop values of every chapter in `data/register.d`; title of the reactor section changed («قلب محک ۱۰ مگاواتی») | All programs of all chapters rerun part by part, December 2026 |
