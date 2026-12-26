"""Chapter 2 pictures: a simulated transverse slice, its sinogram, and the
images rebuilt from it (lessons sec-ch02-e-sinogram, -e-recon, -e-poisson,
-f-gain, -g-pve, -i-tests).

What is simulated: true coincidences only, emitted by a body made of ellipses.
Attenuation is taken as already corrected; there is no scatter and no random
coincidence (A-035, tag c). The line integrals of the ellipses are exact, so the
reconstruction is tested against a known answer. Images: diagrams/data/
ch02-img-*.png; numbers: expected/imaging.txt.
"""
from __future__ import annotations

import os

import numpy as np

import model
from inputs import data, C_LIGHT, range_fwhm
from homayoun.report import Report, write_csv, ROOT

S = data.reg("teach02.slice")
PIX = S["pixel_mm"]                       # mm
N = 200                                   # 400 mm field, N x N pixels
K = int(S["angles"])
X = (np.arange(N) - (N - 1) / 2) * PIX    # pixel and bin centres, mm
TH = np.arange(K) * np.pi / K
SIG = 1.0 / model.FWHM_PER_SIGMA
A, B = (10 * v for v in S["half_axes_cm"])

# ellipses: centre x, y, half axes, added activity (background body = 1)
BODY = [(0, 0, A, B, 1.0)]
TORSO = BODY + [(-78, 8, 48, 66, -0.65), (78, 8, 48, 66, -0.65),
                (0, 46, 28, 24, 1.2), (-70, -18, 10, 10, 3.6),
                (30, -62, 6, 6, 4.0)]
DISC = [(0, 0, 150, 150, 1.0)]


def picture(ell):
    """The true slice on the pixel grid (4 x 4 sub-pixels)."""
    sub = (np.arange(4) - 1.5) / 4 * PIX
    out = np.zeros((N, N))
    for dx in sub:
        for dy in sub:
            xx, yy = np.meshgrid(X + dx, X + dy)
            for cx, cy, a, b, v in ell:
                out += v * (((xx - cx) / a) ** 2 + ((yy - cy) / b) ** 2 <= 1)
    return out / 16


# [start: radon]
def project(ell):
    """Exact line integrals: p[k, i] along the line x cos + y sin = s_i."""
    p = np.zeros((K, N))
    for cx, cy, a, b, v in ell:
        for k, t in enumerate(TH):
            s = X - cx * np.cos(t) - cy * np.sin(t)
            w2 = (a * np.cos(t)) ** 2 + (b * np.sin(t)) ** 2
            p[k] += 2 * v * a * b / w2 * np.sqrt(np.clip(w2 - s * s, 0, None))
    return p
# [end: radon]


FREQ = np.fft.fftfreq(4 * N, PIX)
ROI = slice(N // 2 - 15, N // 2 + 15)        # central 6 x 6 cm


def smooth_rows(p, fwhm):
    """Gaussian blur of every row (detector blur or image smoothing)."""
    h = np.exp(-2 * (np.pi * FREQ * fwhm * SIG) ** 2)
    return np.real(np.fft.ifft(np.fft.fft(p, 4 * N, axis=1) * h, axis=1))[:, :N]


def ramp():
    """Discrete ramp filter (its samples in space sum to zero)."""
    n = np.arange(4 * N)
    n = np.minimum(n, 4 * N - n)
    h = np.zeros(4 * N)
    h[0] = 0.25
    odd = n % 2 == 1
    h[odd] = -1.0 / (np.pi * n[odd]) ** 2
    return np.real(np.fft.fft(h)) / PIX


def back(q, angles=None):
    """Smear every row back over the image and average over the angles."""
    xx, yy = np.meshgrid(X, X)
    use = range(K) if angles is None else angles
    out = np.zeros((N, N))
    for k in use:
        s = xx * np.cos(TH[k]) + yy * np.sin(TH[k])
        out += np.interp(s, X, q[k], left=0, right=0)
    return out * np.pi / len(list(use))


def fbp(p, fwhm=0.0):
    """Filtered back-projection; fwhm = extra smoothing of the result."""
    h = ramp() * np.exp(-2 * (np.pi * FREQ * fwhm * SIG) ** 2)
    q = np.real(np.fft.ifft(np.fft.fft(p, 4 * N, axis=1) * h, axis=1))[:, :N]
    return back(q)


def counts(p, total, rng):
    """Poisson counts whose expected total is `total`; returns counts and the
    factor that turns them back into line integrals."""
    scale = total / p.sum()
    return rng.poisson(np.clip(p, 0, None) * scale), 1 / scale


# ------------------------------------------------------------- time of flight
def events(ell, total, rng):
    """List of `total` events: emission point and line angle."""
    img = picture(ell).ravel()
    idx = rng.choice(img.size, total, p=img / img.sum())
    iy, ix = np.divmod(idx, N)
    jit = rng.random((2, total)) - 0.5
    return (X[ix] + jit[0] * PIX, X[iy] + jit[1] * PIX, rng.integers(0, K, total),
            img.sum() * PIX ** 2)


def tof_and_plain(ell, total, dt_ps, rng, out_fwhm):
    """Two images of the SAME events: the first uses the time difference, the
    second throws it away. Both end with the same smoothing."""
    x, y, k, mass = events(ell, total, rng)
    c, sn = np.cos(TH[k]), np.sin(TH[k])
    lat = rng.normal(scale=S["blur_mm"] * SIG, size=total)       # detector blur
    sg = model.tof_dx_mm(dt_ps, C_LIGHT) * SIG
    lon = rng.normal(scale=sg, size=total)                       # timing error
    s = x * c + y * sn + lat
    edges = np.append(X - PIX / 2, X[-1] + PIX / 2)
    sino = np.histogram2d(k, s, bins=[np.arange(K + 1) - 0.5, edges])[0]
    plain = fbp(sino * mass * K / (total * PIX), out_fwhm)
    mx, my = x + lat * c - lon * sn, y + lat * sn + lon * c
    fx = np.fft.fftfreq(2 * N, PIX)
    vx, vy = np.meshgrid(fx, fx)
    num = np.zeros((2 * N, 2 * N), complex)
    den = np.zeros((2 * N, 2 * N))
    for j in range(K):
        m = k == j
        h = np.histogram2d(my[m], mx[m], bins=[edges, edges])[0]
        along = -vx * np.sin(TH[j]) + vy * np.cos(TH[j])
        g = np.exp(-2 * (np.pi * sg * along) ** 2)
        num += np.fft.fft2(h, (2 * N, 2 * N)) * g
        den += g * g
    post = np.exp(-2 * (np.pi * out_fwhm * SIG) ** 2 * (vx ** 2 + vy ** 2))
    img = np.real(np.fft.ifft2(num / (den / K) * post))[:N, :N]
    return img * mass / (total * PIX ** 2), plain


def png(name, img, vmax, vmin=0.0, crop=None, up=3):
    """Save a grey image, dark = much activity, y axis upwards."""
    from PIL import Image
    g = np.clip((img - vmin) / (vmax - vmin), 0, 1)
    if crop:
        mx, my = (np.abs(X) <= crop[0]), (np.abs(X) <= crop[1])
        g = g[np.ix_(my, mx)]
    im = Image.fromarray(np.uint8(np.round(255 * (1 - g[::-1]))))
    im = im.resize((im.width * up, im.height * up), Image.BICUBIC)
    im.save(os.path.join(ROOT, "diagrams", "data", f"ch02-img-{name}.png"),
            optimize=True)


def disc(img, cx, cy, r):
    xx, yy = np.meshgrid(X, X)
    v = img[(xx - cx) ** 2 + (yy - cy) ** 2 <= r * r]
    return float(v.mean()), float(v.std())


def main():
    r = Report()
    box = (A + 12, B + 12)
    sm = S["smooth_mm"]
    rng = np.random.default_rng(int(S["seed"]))
    total = int(S["counts"])
    r.line("Simulated slice: body 34 x 23 cm, true coincidences only (tag c)")
    truth = picture(TORSO)
    png("truth", truth, 5.0, crop=box)
    p = smooth_rows(project(TORSO), S["blur_mm"])

    # ---- sinogram: the whole slice, and one point in each of its two tumours
    png("sino", p, p.max(), up=3)
    pt = smooth_rows(project([(-70, -18, 4, 4, 1.0), (30, -62, 4, 4, 1.0)]), 4.0)
    png("sino2", pt, 0.75 * pt.max(), up=3)

    # ---- back-projection step by step (no filter), then with the filter
    r.line()
    for m in (1, 4, 12, K):
        ang = [int(round((i + 0.25) * K / m)) % K for i in range(m)]
        bp = back(p, ang) / np.pi
        png(f"bp{m}", bp, bp.max(), crop=box)
    clean = fbp(p)
    png("fbp", clean, 5.0, crop=box)
    rms = np.sqrt(np.mean((clean - truth)[np.abs(truth - 1) < 1e-9] ** 2))
    r.kv("filtered image, uniform tissue: rms error", rms, ".4f", width=46)

    # one hot point: plain back-projection falls as 1/r
    one = back(project([(0, 0, 4, 4, 1.0)]))
    f1 = fbp(project([(0, 0, 4, 4, 1.0)]), 4.0)
    mid = N // 2
    rows = [[X[i], 0.5 * (one[mid, i] + one[mid - 1, i]) / one.max(),
             0.5 * (f1[mid, i] + f1[mid - 1, i]) / f1.max()]
            for i in range(N) if abs(X[i]) <= 80]
    write_csv("diagrams/data/ch02-point.csv", ["x", "plain", "filtered"], rows)
    at = {v: rows[[round(q[0]) for q in rows].index(v)][1] for v in (21, 41)}
    r.kv("plain back-projection, value at 41 / at 21 mm", at[41] / at[21], ".3f",
         width=46)
    r.kv("  1/r predicts 21/41", 21 / 41, ".3f", width=46)

    # ---- the same scan at full, half and quarter counts
    r.line()
    c, f = counts(p, total, rng)
    half = rng.binomial(c, 0.5)
    quarter = rng.binomial(half, 0.5)
    tab = []
    for nm, q, mult in (("full", c, 1), ("half", half, 2), ("quarter", quarter, 4)):
        im = fbp(q * f * mult, sm)
        png(nm, im, 4.0, crop=box)
        tab.append([nm, int(q.sum()), *disc(im, 0, -20, 22)])
        write_csv(f"diagrams/data/ch02-line-{nm}.csv", ["x", "v"],
                  [[X[i], im[int(np.argmin(np.abs(X + 18))), i]]
                   for i in range(N) if abs(X[i]) <= A + 10])
    r.table(["scan", "counts", "mean", "spread"], tab, ["s", "d", ".3f", ".3f"])
    r.line("spread: standard deviation over uniform tissue in one image")

    # ---- noise against counts, many repetitions of a uniform 30-cm disc
    r.line()
    pd = smooth_rows(project(DISC), S["blur_mm"])
    cyl, reps = [], 80
    for mult in (1, 2, 4):
        v = []
        for _ in range(reps):
            q, g = counts(pd, total / mult, rng)
            v.append(fbp(q * g, sm)[ROI, ROI])
        cyl.append(float(np.std(np.array(v), axis=0).mean()))
    r.table(["counts", "noise at centre", "ratio", "sqrt"],
            [[f"1/{m}" if m > 1 else "1", s, s / cyl[0], m ** 0.5]
             for m, s in zip((1, 2, 4), cyl)], ["s", ".4f", ".3f", ".3f"])
    r.line(f"uniform disc 30 cm, {reps} repetitions, {total} counts for 1")

    # ---- time of flight: the same events read in two ways
    r.line()
    dt = data.reg("pet_scanners.vision")[1]
    tt, pp = tof_and_plain(TORSO, total // 4, dt, rng, sm)
    png("tof", tt, 4.0, crop=box)
    png("notof", pp, 4.0, crop=box)
    vt, vp = [], []
    for _ in range(40):
        t1, p1 = tof_and_plain(DISC, total // 4, dt, rng, sm)
        vt.append(t1[ROI, ROI])
        vp.append(p1[ROI, ROI])
    nt = float(np.std(np.array(vt), axis=0).mean())
    npl = float(np.std(np.array(vp), axis=0).mean())
    dx = model.tof_dx_mm(dt, C_LIGHT)
    r.kv("timing resolution / position blur", f"{dt:.0f} ps / {dx:.1f} mm", width=46)
    r.kv("noise at the centre, time thrown away", npl, ".4f", width=46)
    r.kv("noise at the centre, time used", nt, ".4f", width=46)
    r.kv("ratio of the two (simulation)", npl / nt, ".2f", width=46)
    r.kv("sqrt(D/(1.505 dx)), D = 300 mm", (300 / (1.5054 * dx)) ** 0.5, ".2f",
         width=46)
    r.kv("sqrt(D/dx) (Budinger)", (300 / dx) ** 0.5, ".2f", width=46)

    # ---- partial volume: six hot spheres seen with three nuclides
    r.line()
    d_mm = data.reg("pet_materials.nema_iq_spheres_mm")
    blur = {n: model.resolution_budget(data.reg("hs1.crystal_mm")[0], range_fwhm(n),
                                       886.0)["total"] for n in ("F-18", "Ga-68", "Rb-82")}
    for n, g in blur.items():
        png("sph-" + n.split("-")[0], spheres(d_mm, g), 1.0, up=1)
    png("sph-true", spheres(d_mm, 0.0), 1.0, up=1)
    r.line("spheres drawn with FWHM " + ", ".join(
        f"{n} {g:.2f} mm" for n, g in blur.items()))

    # ---- the NEMA image-quality phantom, hot spheres 4:1 in a warm body
    iq = BODY + [(0, 0, 25, 25, -0.85)]
    for i, d in enumerate(d_mm):
        a = np.pi / 2 - i * np.pi / 3
        iq.append((57.2 * np.cos(a), 57.2 * np.sin(a), d / 2, d / 2, 3.0))
    pq = smooth_rows(project(iq), S["blur_mm"])
    q, g = counts(pq, total, rng)
    png("iq", fbp(q * g, sm), 4.5, crop=box)
    r.save("companion/ch02/expected/imaging.txt")


def spheres(d_mm, fwhm):
    """Central slice (0.25 mm grid) of hot spheres in a cold bath after a 3-D
    Gaussian blur: the closed form of the blurred uniform ball."""
    from scipy.special import erf
    s = max(fwhm, 1e-3) * SIG
    xs = np.cumsum([0] + [(a + b) / 2 + 12 for a, b in zip(d_mm[:-1], d_mm[1:])])
    gx = np.arange(-d_mm[0] / 2 - 10, xs[-1] + d_mm[-1] / 2 + 10, 0.25)
    xx, yy = np.meshgrid(gx, np.arange(-25, 25, 0.25) + 0.125)
    out = np.zeros_like(xx)
    a = 1 / (np.sqrt(2) * s)
    for cx, d in zip(xs, d_mm):
        rr, rad = np.maximum(np.hypot(xx - cx, yy), 1e-6), d / 2
        out += (0.5 * (erf(a * (rad - rr)) + erf(a * (rad + rr)))
                - s / (np.sqrt(2 * np.pi) * rr) * (np.exp(-(a * (rr - rad)) ** 2)
                                                   - np.exp(-(a * (rr + rad)) ** 2)))
    return out


if __name__ == "__main__":
    main()
