"""The puzzle once more: scattered service times, both readings of proposal 3,
two proposals together, how little would save each, and which orders help."""
import random

import burst as b
import common as c

A = c.R("alarm")
N, P, G, S, W = A["burst_n"], A["burst_position"], A["burst_gap_s"], A["service_s"], A["burst_window_s"]
M = A["burst_mc_n"]
r = c.wrapped_report()
r.line("proposal 3, the two readings:")
r.kv("ten of the twenty are not shown, the cooling alarm still rings at 48 s", b.hidden_half(N, P, G, S), ".1f", "s")
r.kv("the fault itself makes only ten, 3 s apart, the cooling alarm rings at 24 s", b.burst(N // 2, 9, G, S), ".1f", "s")
r.line()
r.line("two of the middle proposals together:")
r.kv("half the time and half the alarms", b.hidden_half(N, P, G, S / 2), ".1f", "s")
r.kv("half the time and two persons", b.burst(N, P, G, S / 2, servers=2), ".1f", "s")
r.kv("half the alarms and two persons", b.hidden_half(N, P, G, S, servers=2), ".1f", "s")
r.line()
f = {1: lambda n, p, g, s: b.burst(n, p, g, s),
     2: lambda n, p, g, s: b.burst(n, p, g, s / 2),
     3: lambda n, p, g, s: b.hidden_half(n, p, g, s),
     4: lambda n, p, g, s: b.burst(n, p, g, s, servers=2),
     5: lambda n, p, g, s: b.burst(n, p, g, s, "priority")}
r.line("what would just save each middle proposal (one change more):")
for q in (2, 3, 4):
    v = f[q](N, P, G, S)
    pl = max(k for k in range(1, N + 1) if f[q](N, k, G, S) <= W)
    s = S
    while f[q](N, P, G, s) > W:
        s -= 0.05
    r.line(f"  {q}: {v:5.1f} s, {100 * (v / W - 1):4.1f} % over; largest place in time {pl}; "
           f"seconds per alarm {s:5.2f} ({100 * (1 - s / S):4.1f} % less); deadline {100 * (v / W - 1):4.1f} % more")
r.line()
r.line("where the important alarm stands, answered first when somebody is free:")
v = [b.burst(N, k, G, S, "priority") for k in range(1, N + 1)]
r.kv("  smallest and largest over the 20 places", f"{min(v):.0f} {max(v):.0f}", "", "s")
r.line("closed form for two persons against the event count: " +
       str(all(abs(b.two_person_time(k, G, S) - b.burst(N, k, G, S, servers=2)) < 1e-9 for k in range(1, N + 1))))
r.kv("lesson example, two persons, number 8 of 8, 5 s apart", b.burst(8, 8, 5.0, 45.0, servers=2), ".0f", "s")
r.line()
rng = random.Random(A["seed"] + 1)


def draw(e):
    u = lambda: 1 + e * rng.uniform(-1, 1)
    n = max(2, round(N * u()))
    p = min(n, max(1, round(P / N * u() * n)))
    return n, p, G * u(), S * u(), W * u()


r.line(f"all five inputs moved together, {M} draws; per cent in time, proposals 1 to 5:")
for e in (0.10, 0.25, 0.50):
    hit = [0] * 6
    for _ in range(M):
        n, p, g, s, w = draw(e)
        for q in f:
            hit[q] += f[q](n, p, g, s) <= w
    c.publish(**{f"drill_u{int(100 * e)}_{q}": hit[q] / M for q in f})
    r.line(f"  {100 * e:3.0f} %   " + "  ".join(f"{100 * hit[q] / M:6.2f}" for q in f))
r.line()


def scatter(kind, mean):
    if kind == "exp":
        return rng.expovariate(1 / mean)
    import math
    sg = math.sqrt(math.log(1 + kind ** 2))
    return mean * math.exp(sg * rng.gauss(0, 1) - sg * sg / 2)


def one(q, n, p, g, sv):
    if q == 2:
        return b.burst(n, p, g, [x / 2 for x in sv])
    if q == 3:
        arr, k = b.shown_half(n, p, g)
        return b.finish_times(arr, sv[:len(arr)], "arrival", k)[k] - arr[k]
    return b.burst(n, p, g, sv, "priority" if q == 5 else "arrival", 2 if q == 4 else 1)


r.line("service time drawn anew for every alarm, mean 45 s; per cent in time, 1 to 5:")
for kind, nm in ((0.5, "lognormal, sd half the mean"), (1.0, "lognormal, sd equal to mean"), ("exp", "exponential")):
    for e in (0.0, 0.50):
        hit = [0] * 6
        for _ in range(M):
            n, p, g, s, w = draw(e) if e else (N, P, G, S, W)
            sv = [scatter(kind, s) for _ in range(n)]
            for q in f:
                hit[q] += one(q, n, p, g, sv) <= w
        c.publish(**{f"drill_s{kind}_{int(100 * e)}_{q}": hit[q] / M for q in f})
        r.line(f"  {nm:28s} inputs +-{100 * e:2.0f} %  " + "  ".join(f"{100 * hit[q] / M:6.2f}" for q in f))
c.publish(burst_hidden=b.hidden_half(N, P, G, S))
r.save(c.out("l_drill"))
