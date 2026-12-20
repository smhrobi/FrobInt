"""Measure the general Python evaluator. No C++ worker or data files needed."""
import json
from statistics import median
from time import perf_counter
from flint import acb, ctx
import frobint as fi


def cases():
    yield ("dilog", [], [fi.rat(0), fi.rat(1)], [0, 1], [0, "1/2"],
           acb(2).log()**2/2 - acb.pi()**2/12)
    yield ("period", [[1, 0, "-4/3", 0, "1/3"]], [fi.root(0)], [0],
           [0, 1], (acb(1)/3).elliptic_k())
    yield ("pole", [], [fi.rat(1)], [0], [0, 2], acb(0, 1)*acb.pi())


def measure(name, rad, letters, word, path, ref, digits):
    args = (rad, letters, fi.word_rows(word), path)
    fi.evaluate(*args, digits=digits)
    times, errors = [], []
    for _ in range(11):
        t = perf_counter()
        ans = fi.evaluate(*args, digits=digits)
        times.append(perf_counter()-t)
        errors.append(float(abs(ans.values[-1] - ref).upper()))
    if max(errors) >= 10.0**(-digits):
        raise ArithmeticError((name, digits, errors))
    return dict(case=name, digits=digits, steps=len(ans.steps),
                seconds=median(times), max_absolute=max(errors))


if __name__ == "__main__":
    with ctx.workdps(180):
        print(json.dumps([measure(*c, digits=d) for d in (30, 60, 120)
                          for c in cases()], indent=2))
