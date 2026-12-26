"""Run every Chapter 32 program in order (lesson outputs, worked examples,
checks, tables, hand-over, exercises). Order matters: checks reads the lesson
and WE outputs, gen_tables reads checks and the hand-over, handover reads the
lesson outputs, exercises reads we5_spent. l_g_spent and we5_spent are slow
(about 80 s each: the 923-nuclide history is integrated)."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_b2_source", "l_c2_lines", "l_c_core", "l_d_n16", "l_d3_pipe", "l_d2_ar41", "l_d4_offaxis", "l_f3_hall", "l_e_struct", "l_f_targets",
         "l_puzzle", "l_g_spent", "l_g2_carriers", "l_g3_chain", "l_g4_photoneutron", "l_h_cyc", "l_h3_nspec", "l_h2_timeline", "l_i_hotcell", "l_j_patient", "l_patient_mc", "l_chart", "l_k2_sens", "fig_data", "we1_n16", "we2_patient",
         "we3_ar41", "we4_hotcell", "we5_spent", "l_g5_cs134", "l_h4_published", "we6_cyc", "we7_record", "checks",
         "handover", "gen_tables", "exercises"]

if __name__ == "__main__":
    # one process per program: Chapters 32 and 33 both have a model.py and an
    # l_puzzle.py, and a shared process would hand one chapter the other's module
    for name in ORDER:
        print(f"--- {name}", flush=True)
        subprocess.run([sys.executable, "-X", "utf8", os.path.join(HERE, name + ".py")], check=True)
