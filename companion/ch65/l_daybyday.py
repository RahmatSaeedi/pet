r"""A second scheduler for the crews of Chapter 65, written apart from model.list_schedule: it walks through
the calendar half a day at a time and never looks ahead.  Used only as a check.  Raw strings only."""


def walk(tasks, crews, rank, needs_crew, step=0.5):
    """tasks: (name, days, predecessors); rank: larger first.  Returns (length, start days, idle), where
    idle lists the days on which a crew was free although a ready test was waiting."""
    left = {n: d for n, d, _ in tasks}
    pred = {n: set(p) for n, _, p in tasks}
    began, done, running, day, idle = {}, set(), set(), 0.0, []
    while len(done) < len(tasks):
        moved = True
        while moved:                                   # finish and begin everything possible at this instant
            moved = False
            for n in [n for n in running if left[n] <= 0]:
                running.remove(n)
                done.add(n)
                moved = True
            ready = sorted((n for n in pred if n not in began and pred[n] <= done), key=lambda n: (-rank[n], n))
            for n in ready:
                busy = sum(1 for x in running if x in needs_crew)
                if n in needs_crew and busy >= crews:
                    continue
                began[n] = day
                running.add(n)
                moved = True
        busy = sum(1 for x in running if x in needs_crew)
        if busy < crews and any(n not in began and pred[n] <= done and n in needs_crew for n in pred):
            idle.append(day)
        if len(done) == len(tasks):
            break
        for n in running:
            left[n] -= step
        day += step
    return day, began, idle
