"""Run every Chapter 6 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["lesson_energy", "lesson_channels", "lesson_density", "lesson_mfp",
         "lesson_flux", "lesson_1v", "lesson_levels", "lesson_bw",
         "lesson_resonances", "lesson_motion", "lesson_doppler", "lesson_cd_extra",
         "lesson_kinematics", "lesson_scatter", "lesson_maxwell",
         "lesson_collision", "lesson_fission", "lesson_spectrum",
         "lesson_benchmark", "lesson_f_source", "lesson_conventions",
         "lesson_cadmium", "lesson_ghi_cdratio", "lesson_ghi_en",
         "lesson_bound", "figs_v5",
         "we1_thermalize", "we2_maxwell_avg", "we3_hogdahl", "we4_meat",
         "we5_breit_wigner", "we6_mc_slowing", "we7_westcott", "we8_cd_measurement",
         "we9_pfns", "we10_selfshield", "we11_monitors", "we12_data_record",
         "gen_tables", "deliverables", "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
