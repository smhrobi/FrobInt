"""Timings of the engine for the general kernels: powers with any exponent, holonomic kernels."""
import sys, os, time, math
from fractions import Fraction
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests"))
import common
from frobint import G, rat, root, comb, ker, to_acb
from flint import acb, ctx

DS = [int(x) for x in sys.argv[1:]] or [16, 30, 100, 300, 1000]
T = [0, 1]; U = [1, -1]; P3 = [6, 11, 6, 1]
rads = [T, U, P3, [2, 1]]
a1 = ker([1], [1], pows=[(2, Fraction(-1, 3))])
a2 = ker([1, 1], [3, 1], pows=[(2, Fraction(2, 3)), (3, Fraction(-2, 5))])
a3 = ker([1], [1], pows=[(0, "0.25,0.5"), (1, Fraction(-1, 3))])
a4 = comb(-1, 3)
odeK = [["-1/4"], [1, -2], [0, 1, -1]]
Q = lambda s: to_acb(Fraction(s))


def atomK(pt):
    m = Q(pt)
    K = m.elliptic_k(); E = m.elliptic_e()
    return (odeK, pt, [K, (E - (1 - m) * K) / (2 * m * (1 - m))])


kK = ker([1], [1], hols=[(0, 0, 1)])
kT = ker([1], [0, 1, -1], hols=[(0, 0, -2)])
kS = ker([1], [2, 1], [0], hols=[(0, 0, 1)])
cases = {
    "cube roots, fifth root, complex power (w4), 1/5 -> 9/10":
        lambda D: G([a2, a3, a1, a4], ["1/5", "9/10"], radicands=rads, digits=D),
    "the same from 0 to 1 (singular end points)":
        lambda D: G([a2, a3, a1, a4], [0, 1], radicands=rads, digits=D),
    "K(t), root, pole, K sqrt/(t+2) (w4), 1/4 -> 9/10":
        lambda D: G([kK, kS, rat(-1), root(0)], ["1/4", "9/10"], radicands=[[0, 4, 1]], digits=D, hol=[atomK("1/4")]),
    "the same from 0 to 1 (log of K at 1)":
        lambda D: G([kK, kS, rat(-1), root(0)], [0, 1], radicands=[[0, 4, 1]], digits=D, hol=[atomK("1/8")]),
    "1/(t(1-t)K^2), K, pole (w3), 1/4 -> 2/3":
        lambda D: G([kT, kK, rat(-1)], ["1/4", "2/3"], digits=D, hol=[atomK("1/4")]),
}
print("%-58s" % "word" + "".join("%11s" % ("D=%d" % D) for D in DS))
for name, f in cases.items():
    row = []
    for D in DS:
        ctx.prec = int(3.33 * D) + 200
        best = 1e9
        for _ in range(2 if D <= 100 else 1):
            t = time.process_time(); v, r = f(D); best = min(best, time.process_time() - t)
        assert r.log10_error < -D + 2, (name, D, r.log10_error)
        row.append(best)
    print("%-58s" % name + "".join("%9.1f ms" % (1e3 * x) for x in row), flush=True)
