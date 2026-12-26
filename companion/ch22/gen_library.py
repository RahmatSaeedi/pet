"""One-off generator of data/nuclear.d/ch22.yml (decay_heat_library) from the
ENDF/B-VIII.0 decay and NFY zips (NNDC, retrieved 2026-11-28). Not run by
run_all.py. Usage: python gen_library.py DIR OUT  (DIR holds decay.zip and
nfy.zip). Part 1 parses the zips to DIR/parsed.json; part 2 writes OUT."""
import sys

# ---- part 1: parse (ENDF MF8 MT457, MT454/459)
import io
import json
import sys
import zipfile

HERE = sys.argv[1]


def fl(s):
    s = s.strip()
    if not s:
        return 0.0
    # ENDF floats: 1.234567+5, -1.2-3, or plain
    t = s.replace("D", "E")
    for i in range(1, len(t)):
        if t[i] in "+-" and t[i - 1] not in "eE":
            t = t[:i] + "E" + t[i:]
            break
    return float(t)


def fields(line):
    return [line[i * 11:(i + 1) * 11] for i in range(6)]


def records(text, mf, mt):
    out = []
    for ln in text.splitlines():
        if len(ln) < 75:
            continue
        try:
            if int(ln[70:72]) == mf and int(ln[72:75]) == mt:
                out.append(ln)
        except ValueError:
            continue
    return out


def parse_decay(text):
    L = records(text, 8, 457)
    if not L:
        return None
    f = fields(L[0])
    za = fl(f[0]); lis = int(fl(f[2])); liso = int(fl(f[3])); nst = int(fl(f[4]))
    f = fields(L[1])
    thalf = fl(f[0]); npl = int(fl(f[4]))
    vals = []
    i = 2
    while len(vals) < npl:
        vals += [fl(x) for x in fields(L[i])]
        i += 1
    vals = vals[:npl]
    e_lp, e_em, e_hp = vals[0], vals[2], vals[4]
    f = fields(L[i]); i += 1
    ndk6 = int(fl(f[4]))
    dk = []
    while len(dk) < ndk6:
        dk += [fl(x) for x in fields(L[i])]
        i += 1
    dk = dk[:ndk6]
    modes = []
    for j in range(0, ndk6, 6):
        rtyp, rfs, q, dq, br, dbr = dk[j:j + 6]
        modes.append((rtyp, int(rfs), br))
    return dict(Z=int(za // 1000), A=int(za % 1000), liso=liso, stable=nst,
                T=thalf, elp=e_lp, eem=e_em, ehp=e_hp, modes=modes)


def parse_nfy(text, mt):
    L = records(text, 8, mt)
    f = fields(L[0])
    le = int(fl(f[2]))
    i = 1
    sets = []
    for _ in range(le):
        f = fields(L[i]); i += 1
        e = fl(f[0]); nfp4 = int(fl(f[4]))
        v = []
        while len(v) < nfp4:
            v += [fl(x) for x in fields(L[i])]
            i += 1
        v = v[:nfp4]
        y = {}
        for j in range(0, nfp4, 4):
            za, fps, yi, dyi = v[j:j + 4]
            y[(int(za), int(fps))] = (yi, dyi)
        sets.append((e, y))
    return sets


z = zipfile.ZipFile(HERE + "/decay.zip")
dec = {}
for n in z.namelist():
    if not n.endswith(".endf"):
        continue
    d = parse_decay(z.read(n).decode("latin-1"))
    if d is None:
        continue
    key = (d["Z"] * 1000 + d["A"], d["liso"])
    dec[key] = d
print("decay entries", len(dec))

zn = zipfile.ZipFile(HERE + "/nfy.zip")
yields = {}
for nm, f, e0 in (("U235", "ENDF-B-VIII.0_nfy/nfy-092_U_235.endf", 0.0253),
                  ("Pu239", "ENDF-B-VIII.0_nfy/nfy-094_Pu_239.endf", 0.0253),
                  ("Pu241", "ENDF-B-VIII.0_nfy/nfy-094_Pu_241.endf", 0.0253),
                  ("U238", "ENDF-B-VIII.0_nfy/nfy-092_U_238.endf", 5.0e5)):
    t = zn.read(f).decode("latin-1")
    ind = parse_nfy(t, 454)
    cum = parse_nfy(t, 459)
    print(nm, [s[0] for s in ind])
    j = [abs(s[0] - e0) / e0 < 1e-3 for s in ind].index(True)
    yields[nm] = dict(ind=ind[j][1], cum=cum[j][1], E=ind[j][0])

out = dict(decay={f"{k[0]}_{k[1]}": v for k, v in dec.items()},
           yields={nm: {"E": y["E"],
                        "ind": {f"{k[0]}_{k[1]}": v for k, v in y["ind"].items()},
                        "cum": {f"{k[0]}_{k[1]}": v for k, v in y["cum"].items()}}
                   for nm, y in yields.items()})
with open(HERE + "/parsed.json", "w", newline="\n") as fh:
    json.dump(out, fh)
print("ok")

# ---- part 2: write the YAML overlay
HERE, OUT = sys.argv[1], sys.argv[2]
d = json.load(open(HERE + "/parsed.json"))
dec = d["decay"]
SYM = ("n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe "
       "Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn "
       "Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re "
       "Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es "
       "Fm").split()
FISS = [("U235", "U-235"), ("Pu239", "Pu-239"), ("Pu241", "Pu-241"),
        ("U238", "U-238")]


def name(key):
    za, liso = key.split("_")
    za = int(za); Z, A = za // 1000, za % 1000
    m = "" if liso == "0" else ("m" if liso == "1" else "m" + liso)
    return f"{SYM[Z]}-{A}{m}"


def daughters(key):
    za, liso = key.split("_")
    za = int(za); Z, A = za // 1000, za % 1000
    out = []
    for rtyp, rfs, br in dec[key]["modes"]:
        z, a, ok = Z, A, True
        s = f"{rtyp:.6f}".rstrip("0").rstrip(".").replace(".", "")
        for c in s:
            c = int(c)
            if c == 1: z += 1
            elif c == 2: z -= 1
            elif c == 3: pass
            elif c == 4: z -= 2; a -= 4
            elif c == 5: a -= 1
            elif c == 7: z -= 1; a -= 1
            else: ok = False
        if ok:
            out.append(f"{z*1000+a}_{rfs}")
    return out


ys = {nm: d["yields"][nm] for nm, _ in FISS}
start = set()
for nm, _ in FISS:
    start |= {k for k, v in ys[nm]["ind"].items() if v[0] > 0}
start |= {"92239_0", "93239_0"}
seen = {k for k in start if k in dec}
stack = list(seen)
while stack:
    k = stack.pop()
    if dec[k]["stable"] or dec[k]["T"] <= 0:
        continue
    for dk in daughters(k):
        if dk in dec and dk not in seen:
            seen.add(dk); stack.append(dk)
keys = sorted(seen, key=lambda k: (int(k.split("_")[0]), int(k.split("_")[1])))
lines = []
for k in keys:
    D = dec[k]
    modes = ";".join(f"{r:g}:{s}:{b:.6g}" for r, s, b in D["modes"]) if not D["stable"] else ""
    yy = []
    for nm, _ in FISS:
        v = ys[nm]["ind"].get(k, (0.0, 0.0))
        yy.append(f"{v[0]:.6g}")
        yy.append(f"{v[1]:.3g}")
    T = 0.0 if D["stable"] else D["T"]
    lines.append(",".join([name(k), k.split("_")[0], k.split("_")[1],
                           f"{T:.6g}", f"{D['elp']/1e3:.6g}",
                           f"{D['eem']/1e3:.6g}", f"{D['ehp']/1e3:.6g}",
                           modes] + yy))
miss = {}
for nm, _ in FISS:
    miss[nm] = sum(v[0] for k, v in ys[nm]["ind"].items() if v[0] > 0 and k not in dec)
hdr = """# =====================================================================
#  Chapter 22 overlay of data/nuclear-data.yml (merged by homayoun.data).
#  NEW top-level key `decay_heat_library` (the Appendix C generator must
#  learn to print a summary of it or skip it): one CSV table in a YAML
#  block scalar (fast to load), one row per nuclide of the fission-product
#  network of U-235, Pu-239, Pu-241 (thermal) and U-238 (fast) plus
#  U-239 and Np-239 and every descendant.
#  Sources: ENDF/B-VIII.0 decay sublibrary (MF8/MT457: half-life, mean
#  light-particle, electromagnetic and heavy-particle energies, decay modes
#  and branchings) and ENDF/B-VIII.0 neutron fission-yield sublibrary
#  (MF8/MT454 independent yields; England and Rider, ENDF-349), files
#  https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_decay.zip and
#  ENDF-B-VIII.0_nfy.zip, retrieved 2026-11-28 (Brown et al. 2018,
#  Nucl. Data Sheets 148:1). Generated once by a scratch script
#  (research/ch22-notes.md describes it); do not edit by hand.
#  Columns: name, ZA, isomer index, half-life s (0 = stable), mean energy
#  per decay in keV of light particles (beta, electrons; no antineutrinos),
#  of photons (gamma, X), of heavy particles (alpha, recoil, neutrons),
#  decay modes "RTYP:isomer-of-daughter:branching" (ENDF RTYP 1 beta-,
#  2 EC/beta+, 3 IT, 4 alpha, 5 neutron, 6 SF, 7 proton; 1.5 = beta- then
#  neutron), then independent yield and its 1-sigma for U-235 (0.0253 eV),
#  Pu-239 (0.0253 eV), Pu-241 (0.0253 eV) and U-238 (500 keV).
# =====================================================================
"""
with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    fh.write(hdr)
    fh.write("decay_heat_library:\n")
    fh.write('  source: "ENDF/B-VIII.0 decay and NFY sublibraries (NNDC zips), retrieved 2026-11-28"\n')
    fh.write('  columns: "name,ZA,liso,T_s,E_lp_keV,E_em_keV,E_hp_keV,modes,y_U235,dy_U235,y_Pu239,dy_Pu239,y_Pu241,dy_Pu241,y_U238,dy_U238"\n')
    fh.write("  yield_energy_eV: {U-235: 0.0253, Pu-239: 0.0253, Pu-241: 0.0253, U-238: 5.0e+5}\n")
    fh.write("  missing_yield_sum: {" + ", ".join(f"{n2}: {miss[n1]:.4g}" for n1, n2 in FISS) + "}\n")
    fh.write('  missing_note: "independent yield of products that have no entry in the decay sublibrary (very short-lived, far from stability); their decay energy is not in the table"\n')
    fh.write("  table: |\n")
    for ln in lines:
        fh.write("    " + ln + "\n")
print(len(lines), miss)
