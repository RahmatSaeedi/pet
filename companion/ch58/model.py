r"""Chapter 58 model: pure functions for the radiopharmacy as a facility and a quality system.

Nothing here reads a file and nothing here is a limit.  Every function is arithmetic on numbers the
caller passes in; the callers (the lesson programs) take their inputs from the register group
rpharm58 (tag c) and from the book's nuclear data (tag a).  Raw strings only."""
from __future__ import annotations

import math

LN2 = math.log(2.0)


# --------------------------------------------------------------------------- the decay clock
def lam_per_min(half_life_s: float) -> float:
    """Decay constant in 1/min from a half-life in seconds."""
    return LN2 / (half_life_s / 60.0)


def surv(t_min: float, lam: float) -> float:
    """Surviving fraction after t_min minutes."""
    return math.exp(-lam * t_min)


def time_to_fraction(f: float, lam: float) -> float:
    """Minutes until the surviving fraction falls to f."""
    return -math.log(f) / lam


def minute_cost(lam: float) -> float:
    """Fraction of the present activity lost in the next minute (exact)."""
    return 1.0 - math.exp(-lam)


def chain(stage_min, lam):
    """Cumulative times and surviving fractions at the END of each stage."""
    t, rows = 0.0, []
    for d in stage_min:
        t0, t = t, t + d
        rows.append((t0, t, surv(t, lam), surv(t0, lam) - surv(t, lam)))
    return rows


def eob_activity_needed(a_door: float, total_min: float, lam: float, eff: float) -> float:
    """Activity at the start of the chain that leaves a_door at its end."""
    return a_door / (surv(total_min, lam) * eff)


# --------------------------------------------------------------------------- interventions, risk
def p_any(n: int, p: float) -> float:
    """Probability of at least one failure in n independent interventions."""
    return 1.0 - (1.0 - p) ** n


def p_left(n: int, p: float, miss: float) -> float:
    """Chance that a batch is contaminated by n interventions AND passes a test, when the units of one
    bad intervention are all outside the sample with chance miss (independent interventions)."""
    return (1.0 - p * (1.0 - miss)) ** n - (1.0 - p) ** n


def zero_failure_bound(n: int, alpha: float) -> float:
    """Upper confidence bound on a failure probability after n passes and no failure."""
    return 1.0 - alpha ** (1.0 / n)


def runs_for_bound(p: float, alpha: float) -> int:
    """Smallest n whose zero-failure bound is at most p."""
    return int(math.ceil(math.log(alpha) / math.log(1.0 - p)))


def p_detect_poisson(c: float, v: float) -> float:
    """Probability that a sample of volume v from a medium at c per unit volume holds one or more."""
    return 1.0 - math.exp(-c * v)


def volume_for_detection(c: float, conf: float) -> float:
    """Sample volume that finds at least one with probability conf at concentration c."""
    return -math.log(1.0 - conf) / c


def p_at_least_two(mu: float) -> float:
    return 1.0 - math.exp(-mu) * (1.0 + mu)


# --------------------------------------------------------------------------- exposure
def kerma_rate(gamma: float, a_mbq: float, d_m: float) -> float:
    """Point-source air kerma rate in uGy/h; gamma in uGy m2/(MBq h)."""
    return gamma * a_mbq / d_m ** 2


def stokes_speed(d_m: float, mu: float = 1.81e-5, rho: float = 1000.0) -> float:
    """Settling speed in m/s of a sphere of unit density in still air, with the slip correction."""
    kn = 2.0 * 0.066e-6 / d_m
    slip = 1.0 + kn * (1.257 + 0.4 * math.exp(-1.1 / kn))
    return rho * 9.81 * d_m ** 2 * slip / (18.0 * mu)


# --------------------------------------------------------------------------- isolator leak test
def hole_flow(d_m: float, dp_pa: float, cd: float, rho: float) -> float:
    """Volume flow in m3/s through a round hole under a gauge pressure dp."""
    return cd * math.pi / 4.0 * d_m ** 2 * math.sqrt(2.0 * dp_pa / rho)


def hole_diameter(q_m3_s: float, dp_pa: float, cd: float, rho: float) -> float:
    return math.sqrt(4.0 * q_m3_s / (math.pi * cd * math.sqrt(2.0 * dp_pa / rho)))


def decay_rate_pa_s(q_m3_s: float, p_abs: float, v_m3: float) -> float:
    """Pressure fall rate of a closed volume that leaks q (isothermal): dp/dt = -p q / V."""
    return p_abs * q_m3_s / v_m3


def leak_equivalent_of_dp(dp_pa: float, p_abs: float, v_m3: float, t_s: float) -> float:
    """Volume flow that would give a pressure change dp over t_s."""
    return v_m3 * dp_pa / (p_abs * t_s)


def thermal_dp(p_abs: float, d_t: float, t_k: float) -> float:
    """Pressure change of a sealed gas volume for a temperature change d_t (ideal gas, V fixed)."""
    return p_abs * d_t / t_k


# --------------------------------------------------------------------------- cleaning
def logs_from_contact(t_min: float, d_min: float) -> float:
    return t_min / d_min


def level_before_clean(g_per_h: float, interval_h: float, logs: float) -> float:
    """Steady surface load just before a periodic clean: N = gT/(1 - 10^-r)."""
    return g_per_h * interval_h / (1.0 - 10.0 ** (-logs))


# --------------------------------------------------------------------------- sterilizing filter
def survivors_mean(b_per_ml: float, v_ml: float, lrv: float) -> float:
    return b_per_ml * v_ml * 10.0 ** (-lrv)


# --------------------------------------------------------------------------- traceability
def coverage(trace):
    """Requirements with at least one test, and tests that cover nothing (orphans)."""
    covered = [i for i, row in enumerate(trace) if any(row)]
    nt = len(trace[0])
    orphan_tests = [j for j in range(nt) if not any(trace[i][j] for i in range(len(trace)))]
    return covered, orphan_tests


def impact(trace, changed):
    """Tests that touch a changed requirement."""
    nt = len(trace[0])
    return sorted({j for i in changed for j in range(nt) if trace[i][j]})


# --------------------------------------------------------------------------- scheduling
def critical_path(tasks):
    """tasks: name -> (resource, minutes, sample, preds).  Returns (length, tail dict)."""
    tail = {}

    def f(n):
        if n in tail:
            return tail[n]
        succ = [s for s, v in tasks.items() if n in v[3]]
        tail[n] = tasks[n][1] + max([f(s) for s in succ], default=0.0)
        return tail[n]

    for n in tasks:
        f(n)
    return max(tail.values()), tail


def list_schedule(tasks, capacity):
    """Greedy list scheduling, priority = longest remaining path.  Returns name -> (start, end).
    A resource not in capacity (or 'free') has unlimited units."""
    _, tail = critical_path(tasks)
    done, start, end = set(), {}, {}
    free_at = {r: [0.0] * int(k) for r, k in capacity.items()}
    t = 0.0
    pending = set(tasks)
    while pending:
        ready = [n for n in pending
                 if all(p in done and end[p] <= t + 1e-9 for p in tasks[n][3])]
        ready.sort(key=lambda n: -tail[n])
        for n in ready:
            r = tasks[n][0]
            if r in free_at:
                units = free_at[r]
                u = min(range(len(units)), key=lambda i: units[i])
                if units[u] > t + 1e-9:
                    continue
                units[u] = t + tasks[n][1]
            start[n], end[n] = t, t + tasks[n][1]
            done.add(n)
            pending.discard(n)
        future = [e for e in end.values() if e > t + 1e-9]
        future += [x for us in free_at.values() for x in us if x > t + 1e-9]
        if not pending:
            break
        if not future:
            raise RuntimeError("deadlock in list_schedule")
        t = min(future)
    return {n: (start[n], end[n]) for n in tasks}


def work_bound(tasks, capacity):
    """Largest of (total minutes on a resource)/(units): a lower bound on any schedule."""
    best = 0.0
    for r, k in capacity.items():
        tot = sum(v[1] for v in tasks.values() if v[0] == r)
        best = max(best, tot / k)
    return best


def batch_day(n_batches, modules, module_min, turn_min, disp_min, qc_min, qc_stations,
              release_overlap=0.0, stagger=0.0):
    """FIFO production of batches: module -> dispense isolator (1) -> QC (k stations).
    Returns a list of dicts with start/end of each activity and the release time."""
    mod_free = [j * stagger for j in range(modules)]
    disp_free = 0.0
    qc_free = [0.0] * qc_stations
    out = []
    for i in range(n_batches):
        m = min(range(modules), key=lambda j: mod_free[j])
        s = mod_free[m]
        e = s + module_min
        mod_free[m] = e + turn_min
        ds = max(e, disp_free)
        de = ds + disp_min
        disp_free = de
        q = min(range(qc_stations), key=lambda j: qc_free[j])
        qs = max(de, qc_free[q])
        qe = qs + qc_min
        qc_free[q] = qe
        out.append({"i": i + 1, "module": m + 1, "ms": s, "me": e, "ds": ds, "de": de,
                    "qs": qs, "qe": qe, "release": qe - release_overlap * qc_min})
    return out


# --------------------------------------------------------------------------- measuring a decaying sample
def counts_decaying(eps: float, a0_bq: float, lam_per_s: float, t_s: float) -> float:
    """Counts collected in t seconds from a sample of initial activity a0 (decays during counting)."""
    return eps * a0_bq * (1.0 - math.exp(-lam_per_s * t_s)) / lam_per_s


def wait_for_activity(a0: float, a_max: float, lam: float) -> float:
    """Minutes until a sample of activity a0 falls to a_max."""
    return math.log(a0 / a_max) / lam if a0 > a_max else 0.0


def impurity_ratio(rho0: float, lam_prod: float, lam_imp: float, t: float) -> float:
    """Ratio impurity/product after time t (a long-lived impurity: the ratio grows)."""
    return rho0 * math.exp((lam_prod - lam_imp) * t)


# --------------------------------------------------------------------------- release decision
def wait_cost(lam: float, tau_min: float) -> float:
    """Fraction of a batch's value lost by waiting tau minutes."""
    return 1.0 - math.exp(-lam * tau_min)


def breakeven_p(lam: float, tau_min: float, s: float, loss_ratio: float, latency_min: float = 0.0) -> float:
    """Prior bad-batch probability above which waiting for a test of sensitivity s pays:
    wait iff p s L > (1 - e^{-lam (tau+latency)})  (value of a good batch = 1)."""
    return wait_cost(lam, tau_min + latency_min) / (s * loss_ratio)


def breakeven_false_reject(lam: float, tau_min: float, s: float, loss_ratio: float, a: float) -> float:
    """The same when a share a of the good batches is rejected by mistake (small p)."""
    w = wait_cost(lam, tau_min)
    return (w + a * (1.0 - w)) / (s * loss_ratio)


# --------------------------------------------------------------------------- dispensing
def withdrawal_volumes(a_cal_mbq: float, vial_ml: float, dose_mbq: float, lam: float,
                       slot_min: float, n: int, handling_min: float):
    """Volume to draw for each of n doses so that dose_mbq is left handling_min later.
    Slot i is drawn at i*slot_min minutes after the vial's calibration time."""
    vols = []
    for i in range(n):
        t = i * slot_min
        conc = a_cal_mbq * surv(t, lam) / vial_ml
        vols.append(dose_mbq * math.exp(lam * handling_min) / conc)
    return vols


# --------------------------------------------------------------------------- rooms
def supply_flow_m3_s(area_m2: float, height_m: float, ach_per_h: float) -> float:
    return area_m2 * height_m * ach_per_h / 3600.0


def max_people(c_target: float, q_m3_s: float, s_per_person: float) -> float:
    """Number of people at which the well-mixed level S/Q reaches c_target."""
    return c_target * q_m3_s / s_per_person


def gown_minutes(stages: int, per_stage: float, degown: float) -> float:
    return stages * per_stage + degown


# --------------------------------------------------------------------------- pressure order (qualitative step)
def required_edges(rooms, rank, contained, doors):
    """Directed 'must be above' relations from the two rules, one per door:
    R1 the cleaner room is above the less clean one; R2 a contained room is below its neighbour."""
    idx = {n: i for i, n in enumerate(rooms)}
    edges = []
    for a, b in doors:
        ia, ib = idx[a], idx[b]
        if rank[ia] > rank[ib]:
            edges.append((a, b, "R1"))
        elif rank[ib] > rank[ia]:
            edges.append((b, a, "R1"))
        if contained[ia] and not contained[ib]:
            edges.append((b, a, "R2"))
        elif contained[ib] and not contained[ia]:
            edges.append((a, b, "R2"))
    return edges


def conflicts(edges):
    """Doors where the two rules ask for opposite directions."""
    s = {(a, b) for a, b, _ in edges}
    return sorted({tuple(sorted((a, b))) for (a, b) in s if (b, a) in s})


def pressure_levels(nodes, edges):
    """Minimum levels: a node with nothing below it is 0, otherwise 1 + the highest level below it.
    Returns None if the 'above' relation has a cycle."""
    below = {n: set() for n in nodes}
    for a, b, *_ in edges:
        below[a].add(b)
    level, state = {}, {}

    def visit(n):
        if state.get(n) == 1:
            raise ValueError("cycle")
        if n in level:
            return level[n]
        state[n] = 1
        level[n] = 0 if not below[n] else 1 + max(visit(x) for x in below[n])
        state[n] = 2
        return level[n]

    try:
        for n in nodes:
            visit(n)
    except ValueError:
        return None
    return level


def door_flow_m3_s(dp_pa: float, gap_m2: float, cd: float, rho: float) -> float:
    return cd * gap_m2 * math.sqrt(2.0 * dp_pa / rho)


# --------------------------------------------------------------------------- exact search (one operator)
import itertools  # noqa: E402


def best_single_operator(tasks):
    """Exact optimum for ONE operator: try every order of the operator's tasks (sample first)."""
    ops = [n for n, v in tasks.items() if v[0] == "op" and n != "sample"]
    best = None
    for perm in itertools.permutations(ops):
        end, free = {}, 0.0
        order = ["sample"] + list(perm)
        for n in order:
            st = max([free] + [end[p] for p in tasks[n][3] if p in end])
            end[n] = st + tasks[n][1]
            free = end[n]
        for n in tasks:                       # then every non-operator task, in dependency order
            pass
        pending = [n for n in tasks if n not in end]
        while pending:
            for n in list(pending):
                if all(p in end for p in tasks[n][3]):
                    st = max(end[p] for p in tasks[n][3])
                    end[n] = st + tasks[n][1]
                    pending.remove(n)
        mk = max(end.values())
        if best is None or mk < best[0]:
            best = (mk, order)
    return best
