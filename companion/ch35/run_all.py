"""Run every Chapter 35 program in order, one process each (several chapters
have a model.py and a common.py). gen_tables reads checks.json, handover reads
the lesson programs, exercises last; the design studio follows."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["l_c_kerma", "l_c_protect", "l_c_integral", "l_c_levers", "l_d_constraint", "l_d_release",
         "l_e_mird", "l_e_bladder", "l_e_coeff", "l_e_uncertainty", "l_e_patient", "l_e_intake",
         "near_body", "l_f_workflow", "l_f_discrete", "l_f_alara", "l_f_sens", "l_f_robust",
         "l_g_monitor", "l_g_zeros", "l_g_period", "l_g_programme", "l_puzzle",
         "we1_alara", "we2_workflow", "we3_finger", "we4_intake", "we5_family",
         "we6_voiding", "we7_alpha", "we8_monitor", "selfcheck",
         "figdata", "checks", "gen_tables", "handover", "exercises"]
STUDIO = ["ds5_barrier", "ds5_source", "ds5_dose", "ds5_ledger"]

if __name__ == "__main__":
    names = ORDER + ([] if "--no-studio" in sys.argv else STUDIO)
    for name in names:
        print(f"--- {name}", flush=True)
        subprocess.run([sys.executable, "-X", "utf8", os.path.join(HERE, name + ".py")],
                       check=True, stdout=subprocess.DEVNULL)
