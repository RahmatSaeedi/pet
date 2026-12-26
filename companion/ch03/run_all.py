"""Run every Chapter 3 program in order (outputs, CSVs, generated fragments)."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["story", "stability", "decay_table", "kinematics", "compound", "excitation",
         "channels", "purity_zn", "we1_o18pn", "we2_positrons", "we3_cu64",
         "we4_coulomb", "we5_enrichment", "we6_qtable", "we7_sides",
         "we8_qunc", "we9_zn64np", "we10_semf64", "we11_li6",
         "we12_datarecord", "we13_i124", "we14_ngrate", "we15_ga68", "tunnel",
         "ejectile", "yield_o18",
         "gammas", "neutron_xs",
         "exercises"]

if __name__ == "__main__":
    sys.path.insert(0, HERE)
    for name in ORDER:
        print(f"--- {name}", flush=True)
        runpy.run_path(os.path.join(HERE, name + ".py"), run_name="__main__")
