r"""Chapter 70 model: how a small change travels.  Pure functions, no file access.

  chain        flow -> pressure loss -> fan power -> total power -> fuel left in a tank (lesson i-chain)
  elasticity   relative change of the result over relative change of the input, for a small change
  rel          exact relative change
  minutes      beam minutes for an activity below saturation (Chapter 1's equation)
  capture      Lincoln-Petersen and Chapman estimates (Chapter 41)
  gini         Gini coefficient of a list of shares (derivation k-gini)
  equal_pairs  chance pairs among n numbers printed with d significant digits (supplementary lesson)
Raw strings only."""
import math

LN2 = math.log(2.0)


def chain(p: dict, k: float = 1.0) -> dict:
    """The four boxes with the flow multiplied by k."""
    q = p["flow_m3_s"] * k
    dp = p["dp_Pa"] * k ** 2
    fan = q * dp / p["eff"] / 1000.0                                  # kW
    total = fan + p["other_kW"]
    need = total * p["hours"] * p["fuel_L_per_kWh"]
    return dict(flow=q, dp=dp, fan=fan, total=total, need=need, left=p["tank_L"] - need)


def rel(new: float, old: float) -> float:
    return new / old - 1.0


def elasticity(f, k0: float = 1.0, h: float = 1e-5) -> float:
    return (f(k0 + h) - f(k0 - h)) / (2 * h) * k0 / f(k0)


def minutes(a: float, sat: float, t12: float) -> float:
    return -t12 / LN2 * math.log(1.0 - a / sat)


def minutes_elasticity(x: float) -> float:
    """d ln t / d ln A for t = -(T/ln 2) ln(1 - x), x = A/A_sat."""
    return x / ((1.0 - x) * -math.log(1.0 - x))


def capture(n1: int, n2: int, both: int) -> dict:
    seen = n1 + n2 - both
    lp = n1 * n2 / both
    return dict(seen=seen, lp=lp, left=lp - seen, chapman=(n1 + 1) * (n2 + 1) / (both + 1) - 1)


def gini(x: list) -> float:
    n, mean = len(x), sum(x) / len(x)
    return sum(abs(a - b) for a in x for b in x) / (2 * n * n * mean)


def gini_sorted(x: list) -> float:
    """The same number from the ordered list (derivation k-gini)."""
    s, n = sorted(x), len(x)
    return 2 * sum((i + 1) * v for i, v in enumerate(s)) / (n * sum(s)) - (n + 1) / n


def equal_pairs(n: int, digits: int) -> float:
    """Mean number of equal pairs among n numbers whose `digits` leading digits are taken as equally likely."""
    return n * (n - 1) / 2 / (9 * 10 ** (digits - 1))


def reach(edges: list, start: str) -> list:
    """Every node a path from `start` leads to (Chapter 63's search, level by level)."""
    seen, front = [], [start]
    while front:
        nxt = [b for a, b in edges if a in front and b not in seen and b != start]
        front = list(dict.fromkeys(nxt))
        seen += front
    return seen
