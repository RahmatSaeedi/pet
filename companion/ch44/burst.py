"""Chapter 44: a burst of alarms from one fault, answered one at a time.

Plain queue arithmetic on teaching inputs (tag c). It says when an alarm is
finished; it is not a console specification and it judges nobody."""
from __future__ import annotations

import random


def finish_times(arrive, service, order="arrival", key=None, servers=1, rng=None):
    """Finish time of every alarm (s). One server never breaks off an alarm.
    order: 'arrival' (first come, first answered), 'last' (newest first),
    'priority' (alarm `key` first when somebody becomes free), 'random'."""
    n = len(arrive)
    svc = service if isinstance(service, (list, tuple)) else [service] * n
    free = [0.0] * servers
    done = [None] * n
    left = set(range(n))
    while left:
        k = min(range(servers), key=lambda i: free[i])
        t = max(free[k], min(arrive[i] for i in left))
        here = [i for i in left if arrive[i] <= t + 1e-9]
        if order == "priority" and key in here:
            j = key
        elif order == "last":
            j = max(here, key=lambda i: arrive[i])
        elif order == "random":
            j = rng.choice(sorted(here))
        else:
            j = min(here, key=lambda i: (arrive[i], i))
        done[j] = t + svc[j]
        free[k] = done[j]
        left.remove(j)
    return done


def burst(n, position, gap, service, order="arrival", servers=1, rng=None):
    """Time from the ringing of alarm `position` (1-based) to its answer (s)."""
    arr = [gap * i for i in range(n)]
    k = position - 1
    return finish_times(arr, service, order, k, servers, rng)[k] - arr[k]


def shown_half(n, position, gap):
    """Rings of the alarms that stay on the panel when every second one is not
    shown and number `position` is kept at its own moment. -> arrivals, index."""
    keep = [i for i in range(1, n + 1) if (i - position) % 2 == 0]
    return [gap * (i - 1) for i in keep], keep.index(position)


def hidden_half(n, position, gap, service, order="arrival", servers=1, svc=None):
    """Proposal 3 as the opening tells it: half of the alarms are not shown and
    the marked alarm still rings at its own moment."""
    arr, k = shown_half(n, position, gap)
    s = service if svc is None else svc[:len(arr)]
    return finish_times(arr, s, order, k, servers)[k] - arr[k]


def two_person_time(k, gap, service):
    """Closed form for two persons on one list, 2 gap <= service."""
    return (k + 1) // 2 * service - (k - 1 if k % 2 else k - 2) * gap


def with_background(n, position, gap, service, rate_h, order, rng):
    """As burst(), with Poisson alarms of the quiet day mixed in, and possibly
    one of them being answered when the fault comes."""
    k = position - 1
    arr = [gap * i for i in range(n)]
    t = 0.0
    if rate_h > 0:
        busy = rate_h * service / 3600.0
        if rng.random() < busy:            # somebody is already at an alarm
            arr = [a for a in arr]
            head = rng.random() * service
        else:
            head = 0.0
        extra = []
        while True:
            t += rng.expovariate(rate_h / 3600.0)
            if t > gap * n:
                break
            extra.append(t)
    else:
        head, extra = 0.0, []
    all_arr = arr + extra + ([-1e-6] if head else [])
    svc = [service] * (len(arr) + len(extra)) + ([head] if head else [])
    return finish_times(all_arr, svc, order, k, 1, rng)[k] - arr[k]
