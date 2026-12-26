"""Run every Chapter 7 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["phase_space", "lesson_b_current", "balance", "lesson_c_numbers",
         "sn_moments", "dcoef", "validity", "lesson_d_legendre",
         "lesson_d_angular", "lesson_d_validity", "kernels", "moderators",
         "lesson_e_diffusion", "interface", "milne", "albedo_table",
         "lesson_j_iteration", "lesson_j_sweep", "lesson_j_size", "bare_k", "lesson_g_modes",
         "lesson_g_sphere", "lesson_g_bessel", "shapes", "modified", "minvol",
         "lesson_h_buckling", "lesson_h_shape", "lesson_h_hrr", "lesson_h_split", "fd_order",
         "dominance", "lesson_i_threecell", "lesson_i_twocell",
         "lesson_i_wielandt", "lesson_pictures",
         "we1_point", "we2_critical", "we3_peaking", "we4_albedo_slab",
         "we5_fd_power", "we6_failure", "we7_sn_verify", "we8_mc_walk",
         "we9_albedo", "we10_hrr_bare", "we11_wielandt", "we12_column",
         "we13_cylinder", "we14_methods", "deliverables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        if not os.path.exists(os.path.join(HERE, name + ".py")):
            sys.exit(f"run_all: missing {name}.py")
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
