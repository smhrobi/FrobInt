"""Timings for many words at once and for hard end points."""
import sys, os, time, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests"))
import common
from frobint import G, rat, root, comb, ker, evaluate, trie_rows, system_rows
from flint import acb, ctx

p1 = [10, 7, 1]; p2 = [21, 10, 1]; q4 = [0, 36, 49, 14, 1]
rads = [p1, p2, q4]
letters = [rat(0), rat(-1), root(0), root(1), comb(-3, 2)]
print("all words up to weight w over 5 letters (2 quadratic roots, 1 elliptic), path 1/5 -> 9/10")
for w, D in ((4, 30), (5, 30), (6, 30), (5, 100), (5, 300)):
    words = [list(x) for k in range(1, w + 1) for x in itertools.product(range(5), repeat=k)]
    rows, idx = trie_rows(words)
    t = time.perf_counter()
    res = evaluate(rads, letters, rows, ["1/5", "9/10"], digits=D)
    dt = time.perf_counter() - t
    print("  weight <= %d: %6d words, digits %4d: %8.2f s  = %6.1f microseconds per word, error 1e%.0f"
          % (w, len(words), D, dt, 1e6 * dt / len(words), res.log10_error))
print("one word at hard end points (weight 4, two roots + elliptic), 30 digits")
word = [root(0), rat(-1), comb(-3, 2), root(1)]
for path in (["1/5", "9/10"], [0, "999999/1000000"], [0, "1/1000000000000"], [0, 1000000], [0, ("0", "1/10000")],
             ["-1999999/1000000", "-1/1000000"]):
    t = time.perf_counter()
    v, r = G(word, path, radicands=rads, digits=30)
    dt = time.perf_counter() - t
    print("  %-36s %8.2f ms  steps %3d  error 1e%.0f" % (path, 1e3 * dt, len(r.steps), r.log10_error))
print("weight 8 and 12, 30 and 300 digits")
for n in (8, 12):
    word = ([root(0), rat(-1), comb(-3, 2), root(1), rat(0), rat(-1)] * 2)[:n]
    for D in (30, 300):
        t = time.perf_counter()
        v, r = G(word, ["1/5", "9/10"], radicands=rads, digits=D)
        print("  weight %2d digits %4d: %8.2f ms  error 1e%.0f" % (n, D, 1e3 * (time.perf_counter() - t), r.log10_error))
