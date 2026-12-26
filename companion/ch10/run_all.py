"""Run every Chapter 10 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["constants", "infinite", "bare_roots", "one_vs_two", "power_iter",
         "reflector_modes", "slab_shapes", "hrr_build", "trap_balance",
         "burned_ring", "one_group_trap", "burnup_k",
         "albedo",
         "we1_slab", "we2_savings", "we3_trap", "we4_bare_cyl", "we5_trade",
         "we6_constants_check", "we7_materials", "we8_axial", "we9_water_gap",
         "we10_target_load", "we11_uncertainty", "we12_positions", "lessons",
         "lessons_de", "lessons_fg", "lessons_m", "lessons_hi",
         "lessons_o", "lessons_v", "lessons_w", "figures_v5", "handover",
         "verify", "deliverables",
         "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
