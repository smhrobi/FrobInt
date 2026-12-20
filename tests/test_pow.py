"""General exponents: cube roots, real and complex powers (hypergeometric-type kernels)."""
import common, sys, time
from fractions import Fraction
from frobint import G, rat, root, comb, ker, num, evaluate, to_acb
from flint import acb, arb, ctx

D = int(sys.argv[1]) if len(sys.argv) > 1 else 50
ctx.prec = int(3.33 * D) + 300
nfail = 0; ntest = 0


def check(name, val, ref, tol=None):
    global nfail, ntest
    ntest += 1
    d = common.log10abs(val - ref) - max(0.0, common.log10abs(ref))
    ok = d < (tol if tol else -D + 3)
    if not ok:
        nfail += 1
    print("%-4s %-70s diff 1e%.0f" % ("ok" if ok else "FAIL", name, d))


def A(x):
    return to_acb(Fraction(x)) if not isinstance(x, acb) else x


def beta(a, b):
    return (A(a).gamma() * A(b).gamma()) / (A(a) + A(b)).gamma()


pi = acb.pi()
T = [0, 1]          # t
U = [1, -1]         # 1 - t
# ---- 1. Beta integrals: both end points singular, any exponents
for a, b in (("1/3", "5/7"), ("1/2", "1/2"), ("7/3", "1/5"), ("0.37", "2.5")):
    w = [ker([1], [1], pows=[(0, Fraction(a) - 1), (1, Fraction(b) - 1)])]
    v, r = G(w, [0, 1], radicands=[T, U], digits=D)
    check("Beta(%s, %s)" % (a, b), v, beta(a, b))
ac = acb("0.5", "0.75"); bc = acb("1.25", "-0.5")
w = [ker([1], [1], pows=[(0, ac - 1), (1, bc - 1)])]
v, r = G(w, [0, 1], radicands=[T, U], digits=D)
check("Beta with complex exponents", v, ac.gamma() * bc.gamma() / (ac + bc).gamma())
v, r = G([ker([1], [1], pows=[(0, Fraction(-1, 3))])], [0, 1], radicands=[[1, 0, 0, -1]], digits=D)
check("Int_0^1 (1-t^3)^(-1/3) = 2 pi/(3 sqrt 3)", v, 2 * pi / (3 * acb(3).sqrt()))
# ---- 2. Euler integral of 2F1, exponents a, b, c and argument z
for (a, b, c, z) in (("1/3", "1/2", "7/4", "1/3"), ("0.3", "1.2", "2.9", "-2"), ("1/2", "1/3", "3/2", ("1/2", "3/4"))):
    zz = num(z)
    if isinstance(z, tuple):
        V = [1, acb(-zz.real, -zz.imag)]
    else:
        V = [1, str(-Fraction(z))]
    fa, fb, fc = Fraction(a), Fraction(b), Fraction(c)
    w = [ker([1], [1], pows=[(0, fb - 1), (1, fc - fb - 1), (2, -fa)])]
    v, r = G(w, [0, 1], radicands=[T, U, V], digits=D)
    check("2F1(%s,%s;%s;%s) by its Euler integral" % (a, b, c, z), v,
          beta(fb, fc - fb) * zz.hypgeom_2f1(A(fa), A(fb), A(fc)))
# ---- 3. regularisation with a divergent power: finite part
v, r = G([ker([1], [1], pows=[(0, Fraction(-3, 2))])], [0, "2/3"], radicands=[T], digits=D)
check("finite part of Int_0^x t^(-3/2): -2/sqrt(x)", v, -2 / (acb(2) / 3).sqrt())
v, r = G([ker([1], [1], pows=[(0, Fraction(-4, 3))]), rat(-1)], [0, "2/3"], radicands=[T], digits=D)
x = acb(2) / 3
ref = None
# Int_0^x t^(-4/3) log(1+t) dt converges: compare with series  sum (-1)^(n+1) x^(n-1/3)/(n (n-1/3))
s = acb(0)
for n in range(1, 4000):
    term = (-1) ** (n + 1) * (acb(n) - acb(1) / 3) ** (-1) / n * (x.log() * (acb(n) - acb(1) / 3)).exp()
    s += term
    if common.log10abs(term) < -D - 8:
        break
check("G(t^(-4/3), -1; 0 -> 2/3) against its series", v, s)
# ---- 4. identities with cube roots, a fifth root and a complex power
P3 = [6, 11, 6, 1]              # (t+1)(t+2)(t+3)
rads = [T, U, P3, [2, 1]]
a1 = ker([1], [1], pows=[(2, Fraction(-1, 3))])
a2 = ker([1, 1], [3, 1], pows=[(2, Fraction(2, 3)), (3, Fraction(-2, 5))])
a3 = ker([1], [1], pows=[(0, acb("0.25", "0.5")), (1, Fraction(-1, 3))])
a4 = comb(-1, 3)
a5 = rat(0)


def g(word, path, **kw):
    return G(word, path, radicands=rads, digits=D, **kw)[0]


for path in (["1/5", "3/4"], [0, "1/2"], [0, 1], ["1/4", ("1/2", "1/2"), "3/4"]):
    check("shuffle w1 x w1 %s" % (path,), g([a1], path) * g([a3], path), g([a1, a3], path) + g([a3, a1], path))
    check("shuffle w2 x w1 %s" % (path,), g([a2, a3], path) * g([a4], path),
          g([a4, a2, a3], path) + g([a2, a4, a3], path) + g([a2, a3, a4], path))
    check("shuffle with trailing 0 %s" % (path,), g([a3, a5], path) * g([a1], path),
          g([a1, a3, a5], path) + g([a3, a1, a5], path) + g([a3, a5, a1], path))
w = [a1, a3, a2, a4]
lhs = g(w, ["1/5", "9/10"])
rhs = acb(0)
for k in range(len(w) + 1):
    left = g(w[:k], ["1/2", "9/10"]) if k > 0 else acb(1)
    right = g(w[k:], ["1/5", "1/2"]) if k < len(w) else acb(1)
    rhs += left * right
check("path composition, weight 4", lhs, rhs)
for th in (0.12, 0.45):
    check("step size %.2f" % th, g(w, ["1/5", "9/10"], theta=th), lhs)
# monodromy of a cube root: one turn around t = 0 multiplies t^(1/3) by exp(2 pi i/3)
v, r = G([ker([1], [1], pows=[(0, Fraction(-2, 3))])], [1, (0, 1), -1, (0, -1), 1], radicands=[T], digits=D)
check("loop around the branch point of t^(1/3)", v, 3 * ((2 * pi * acb(0, 1) / 3).exp() - 1))
# ---- 5. weight 2 against a rigorous numerical integration (analytic region)
lo, hi = acb(1) / 5, acb(4) / 5
fa, fb = Fraction(1, 3), Fraction(3, 4)


def inner(t):          # Int_lo^t s^(fa-1) ds
    return ((t.log() * A(fa)).exp() - (lo.log() * A(fa)).exp()) / A(fa)


def integrand(t, analytic):
    return ((1 - t).log() * (A(fb) - 1)).exp() * inner(t) / (t + 2)


ref = acb.integral(integrand, lo, hi, rel_tol=2.0 ** (-90))
w = [ker([1], [2, 1], pows=[(1, fb - 1)]), ker([1], [1], pows=[(0, fa - 1)])]
v, r = G(w, ["1/5", "4/5"], radicands=[T, U], digits=30)
check("weight 2 with two fractional powers vs numerical integration", v, ref, tol=-24)
# ---- 6. timing
t0 = time.perf_counter(); v, r = G([a2, a3, a1, a4], ["1/5", "9/10"], radicands=rads, digits=30); t1 = time.perf_counter()
print("time, weight 4 with cube roots, fifth root and complex power, 30 digits: %.2f ms, %d charts" % (1e3 * (t1 - t0), len(r.steps)))
t0 = time.perf_counter(); v, r = G([a2, a3, a1, a4], [0, 1], radicands=rads, digits=30); t1 = time.perf_counter()
print("time, the same from 0 to 1 (two singular end points): %.2f ms, %d charts" % (1e3 * (t1 - t0), len(r.steps)))
print("\n%d tests, %d failures (digits %d)" % (ntest, nfail, D))
sys.exit(1 if nfail else 0)
