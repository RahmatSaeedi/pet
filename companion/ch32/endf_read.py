"""Minimal ENDF-6 readers used ONLY by build_overlay.py (one-off data build).

mf3(file, mt)  -> (E eV, sigma b, QM, QI) of an MF3 section (lin-lin tabulation).
decay(file)    -> (T1/2 s, [E_lp, dE, E_em, dE, E_hp, dE] eV, modes, spectra)
spectra[STYP] = dict(ERAV eV, lines [(E eV, dE, I per decay)]), STYP 0 gamma,
1 beta-, 2 EC/beta+, 4 alpha, 8 electrons, 9 X-ray + annihilation.
"""
import numpy as np


def _f(s):
    s = s.strip()
    if not s:
        return 0.0
    for i in range(len(s) - 1, 0, -1):
        if s[i] in "+-" and s[i - 1] not in "eE+- ":
            s = s[:i] + "e" + s[i:]
            break
    return float(s)


def mf3(fn, mt):
    lines = open(fn).read().split("\n")
    head = None
    for k, l in enumerate(lines):
        if l[70:72].strip() == "3" and l[72:75].strip() == str(mt):
            head = k
            break
    if head is None:
        return None
    c = lines[head + 1]
    qm, qi = _f(c[0:11]), _f(c[11:22])
    nr, npt = int(c[44:55]), int(c[55:66])
    k = head + 2 + (nr + 2) // 3
    vals = []
    while len(vals) < 2 * npt:
        l = lines[k]
        k += 1
        for j in range(6):
            if len(vals) < 2 * npt:
                vals.append(_f(l[11 * j:11 * j + 11]))
    v = np.array(vals)
    return v[0::2], v[1::2], qm, qi


def decay(fn):
    L = open(fn).read().split("\n")
    k = 0
    while not (L[k][70:72] == " 8" and L[k][72:75] == "457"):
        k += 1

    def rec(j):
        l = L[j]
        return [_f(l[0:11]), _f(l[11:22]), int(l[22:33]), int(l[33:44]),
                int(l[44:55]), int(l[55:66])]

    def lst(j):
        h = rec(j)
        v = []
        q = j + 1
        while len(v) < h[4]:
            l = L[q]
            q += 1
            for i in range(6):
                if len(v) < h[4]:
                    v.append(_f(l[11 * i:11 * i + 11]))
        return h, v, q

    nsp = rec(k)[5]
    h, v, k = lst(k + 1)
    T = h[0]
    E = v
    h, vm, k = lst(k)
    modes = [(vm[i], vm[i + 1], vm[i + 2], vm[i + 4]) for i in range(0, len(vm), 6)]
    spectra = {}
    for _ in range(nsp):
        hh, vv, k = lst(k)
        styp, ner = hh[1], hh[5]
        lines = []
        for _i in range(ner):
            h2, v2, k = lst(k)
            lines.append((h2[0], h2[1], v2[2]))
        spectra[styp] = dict(ERAV=vv[2], lines=lines)
    return T, E, modes, spectra
