"""WE 52-5 (D): UPS for a PET/CT room and for the cyclotron control; why not the cyclotron RF."""
import common as c
import model as m
from homayoun.report import Report

W = c.R("we_inputs")["we5"]
u, b = c.UPS, c.BAT
r = Report()
# [start: solve]
S_avg = W["scan_avg_kW"] / W["scan_pf"]
S_pk = W["peak_kVA"] + W["cyc_ctrl_kW"] / W["cyc_ctrl_pf"]
sizes = [40.0, 60.0, 80.0, 100.0, 120.0]
size = m.choose_size(S_pk, sizes)
P_dc = (W["scan_avg_kW"] + W["cyc_ctrl_kW"]) / u["eta_inv"]
V_end = b["n_cells"] * b["V_cell_end"]
I_end = m.battery_const_power_current(P_dc * 1e3, V_end)
C_des = m.battery_design(
    m.peukert_capacity_Ah(I_end, W["autonomy_h"], b["H_rate_h"],
                          b["peukert_k"]),
    b["aging"], b["temp_factor"], b["margin"])
# [end: solve]
r.kv("scanner average S", S_avg, ".2f", "kVA")
r.kv("peak S (pulse + cyclotron control)", S_pk, ".2f", "kVA")
r.kv("chosen UPS size", size, ".0f", "kVA")
r.kv("battery DC power", P_dc, ".2f", "kW")
r.kv("current at end of discharge", I_end, ".1f", "A")
r.kv("design capacity for 0.5 h", C_des, ".1f", "Ah")
E_cyc_ctrl = W["cyc_ctrl_kW"] / u["eta_inv"] * W["ctrl_autonomy_h"]
r.kv("energy: cyclotron control for 2 h", E_cyc_ctrl, ".2f", "kWh")
E_cyc = c.CYC["P_in_beam_kW"] / u["eta_inv"] * W["cyc_run_min"] / 60.0
r.kv("energy: cyclotron beam-on for 10 min", E_cyc, ".2f", "kWh")
r.kv("ratio", E_cyc / E_cyc_ctrl, ".2f")
r.kv("UPS efficiency at the average load", m.ups_efficiency((W["scan_avg_kW"] + W["cyc_ctrl_kW"]) / (size * u["pf_out"]), u["p0_frac"], u["a_loss"], u["k_loss"]) * 100, ".2f", "%")
r.save(c.out("we5"))
