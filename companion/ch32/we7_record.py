"""WE 32-7: source decision record. Every source of the campus on the SAME
yardstick, the air-kerma rate of the unshielded point source at 1 m (Gy/h),
for one stated state of each source. The values are READ from the lesson
outputs of this chapter. A ranking of sources, NOT of risks or doses."""
import common as c

r = c.Report()
d = "companion/ch32/expected/"
rows = [
    ["N-16 in the outlet pipe", "reactor running", c.printed(d + "l_d3_pipe.txt", "  kerma there") * 1e-6],
    ["cyclotron targets, F-18", "end of bombardment", c.printed_col(d + "l_h_cyc.txt", "0 ", 1) * 1e-6],
    ["steel bolt", "just out of the row", c.printed_col(d + "l_e_struct.txt", "0 ", 5) * 1e-6],
    ["steel bolt", "a year later", c.printed_col(d + "l_e_struct.txt", "1 a", 5) * 1e-6],
    ["window foil", "after a year of use", c.printed_col(d + "l_h_cyc.txt", "0 ", 3) * 1e-6],
    ["spent element", "1 d after discharge", c.printed_col(d + "l_g_spent.txt", "1 d", 5)],
    ["spent element", "1 a after discharge", c.printed_col(d + "l_g_spent.txt", "1 a", 5)],
    ["spent element", "10 a after discharge", c.printed_col(d + "l_g_spent.txt", "10 a", 5)],
    ["N-16 water, 1 s of flow", "leaving the core", c.printed_col(d + "l_d_n16.txt", "0 ", 4) * 1e-6],
    ["Lu-177 capsule", "end of irradiation", c.printed_col(d + "l_f_targets.txt", "Lu-177", 3)],
    ["hot cell, shared", "peak of the week", c.printed(d + "l_i_hotcell.txt", "peak kerma yardstick (one shared cell)")],
    # PREFERRED basis (D-969): lesson d2 teaches the axis-disc FIRST PASS,
    # which lesson f2 supersedes and handover.py itself marks as superseded.
    # Ranking from the retired value published Ar-41 17.9 % high on the
    # preferred base. Kerma is linear in activity, so scaling d2's kerma by
    # the exact integrated/disc ratio f2 already prints gives the preferred
    # number exactly, with no new data source and no change to the teaching.
    ["Ar-41, tube D = 6 cm", "saturated, section-integrated",
     c.printed(d + "l_d2_ar41.txt", "kerma at 1 m, saturated, point source")
     * c.printed(d + "l_d4_offaxis.txt",
                 "exact route: integrated / disc, quadrature") * 1e-6],
    ["PET patient, bare", "end of uptake", c.printed_col(d + "l_j_patient.txt", "end of uptake", 4) * 1e-6],
]
rows.sort(key=lambda x: -x[2])
r.table(["source", "state", "Gy/h at 1 m"], rows, ["", "", ".2e"])
r.line("unshielded point source of the stated state; a RANKING OF SOURCES,")
r.line("not of risks, doses or adequacy of any shield")
r.save(c.out("we7_record"))
