"""Tests of the engine with square-root letters: closed forms, elliptic integrals, identities
valid for every alphabet, sign tracking, regularisation, values of FrobGGPL 0.2."""
import common, sys, time
from frobint import G, rat, root, comb, ker, num, evaluate, word_rows, trie_rows, system_rows
from flint import acb, arb, ctx

D = int(sys.argv[1]) if len(sys.argv) > 1 else 60
ctx.prec = int(3.33 * D) + 300
TOL = -D + 3            # log10 of the tolerance
nfail = 0
ntest = 0


def check(name, val, ref, tol=None):
    global nfail, ntest
    ntest += 1
    import math
    d = common.log10abs(val - ref) - max(0.0, common.log10abs(ref))
    ok = d < (math.log10(tol) if tol else TOL)
    if not ok:
        nfail += 1
    print("%-4s %-58s diff 1e%.0f" % ("ok" if ok else "FAIL", name, d))


I = acb(0, 1)
pi = acb.pi()

# ------------------------------------------------------------------ 1. closed forms, one root
p = [0, 4, 1]                      # t(t+4)
for x in ["1", "1/3", "7/2", ("1/2", "1/3")]:
    xv = num(x)
    v, _ = G([root(0)], [0, x], radicands=[p], digits=D)
    check("G(sqrt[t(t+4)];0->%s) = 2 asinh(sqrt(x)/2)" % (x,), v, 2 * (xv.sqrt() / 2).asinh())
    v2, _ = G([root(0), root(0)], [0, x], radicands=[p], digits=D)
    check("G(r,r;0->%s) = G(r)^2/2" % (x,), v2, v * v / 2)
    v3, _ = G([root(0), root(0), root(0)], [0, x], radicands=[p], digits=D)
    check("G(r,r,r;0->%s) = G(r)^3/6" % (x,), v3, v * v * v / 6)
q = [1, 0, -1]                     # 1 - t^2
v, _ = G([root(0)], [0, "1/2"], radicands=[q], digits=D); check("asin(1/2) = pi/6", v, pi / 6)
v, _ = G([root(0)], [0, 1], radicands=[q], digits=D); check("end at a branch point: pi/2", v, pi / 2)
v, _ = G([root(0)], [1, "1/2"], radicands=[q], digits=D); check("base at a branch point, going left: -pi/3", v, -pi / 3)
v, _ = G([root(0)], [-1, 1], radicands=[q], digits=D); check("branch point to branch point: pi", v, pi)
# second-kind pole at a branch point: kernel 1/(t sqrt(t(t+4))), primitive -sqrt((t+4)/t)/2
v, _ = G([comb(0, 0)], [1, 2], radicands=[p], digits=D)
check("pole at branch point, 1->2", v, -(acb(3).sqrt()) / 2 + acb(5).sqrt() / 2)
v, _ = G([comb(0, 0)], [0, 2], radicands=[p], digits=D)
check("the same, regularised base 0", v, -(acb(3).sqrt()) / 2)

# ------------------------------------------------------------------ 2. elliptic integrals
for m in ["1/3", "-2", "9/10"]:
    mv = num(m)
    mq = [1, 0, 0, 0, 0]
    # (1-t^2)(1-m t^2) = 1 - (1+m) t^2 + m t^4 ; rational coefficients
    from flint import fmpq
    a, b = (m.split("/") + ["1"])[:2]
    mf = fmpq(int(a), int(b))
    rad = [1, 0, "%d/%d" % ((-(1 + mf)).p, (-(1 + mf)).q), 0, "%d/%d" % (mf.p, mf.q)]
    v, _ = G([root(0)], [0, 1], radicands=[rad], digits=D)
    check("complete K(m=%s), end at branch point" % m, v, mv.elliptic_k())
    v, _ = G([root(0)], [0, "1/2"], radicands=[rad], digits=D)
    check("incomplete F(pi/6|m=%s)" % m, v, acb.elliptic_f(pi / 6, mv))
    v, _ = G([ker([1, 0, "%d/%d" % ((-mf).p, (-mf).q)], [1], [0])], [0, 1], radicands=[rad], digits=D)
    check("second kind: E(m=%s) = Int (1-m t^2)/y" % m, v, mv.elliptic_e())

# ------------------------------------------------------------------ 3. shuffle and composition
p1 = [10, 7, 1]; p2 = [21, 10, 1]; q4 = [0, 36, 49, 14, 1]; s6 = [-36, 0, 49, 0, -14, 0, 1]
rads = [p1, p2, q4, s6]
A = root(0); B = comb(-1, 2); C = root(3); E = rat(0); F = comb("1/3", 1); H = ker([2, 1], [5, 0, 1], [0, 1])


def g(word, path, **kw):
    v, _ = G(word, path, radicands=rads, digits=D, **kw)
    return v


for path in (["1/5", "3/4"], [0, "1/2"], ["1/4", ("1/2", "1/2"), "3/4"]):
    check("shuffle w1 x w1 %s" % (path,), g([A], path) * g([B], path), g([A, B], path) + g([B, A], path))
    check("shuffle w2 x w1 %s" % (path,), g([A, C], path) * g([H], path),
          g([H, A, C], path) + g([A, H, C], path) + g([A, C, H], path))
    check("shuffle with trailing 0 %s" % (path,), g([F, E], path) * g([B], path),
          g([B, F, E], path) + g([F, B, E], path) + g([F, E, B], path))
w = [A, F, B, H]
a_, b_, c_ = "1/5", "1/2", "9/10"
lhs = g(w, [a_, c_])
rhs = acb(0)
for k in range(len(w) + 1):
    left = g(w[:k], [b_, c_]) if k > 0 else acb(1)
    right = g(w[k:], [a_, b_]) if k < len(w) else acb(1)
    rhs += left * right
check("path composition, weight 4, four radicands", lhs, rhs)

# ------------------------------------------------------------------ 4. independence of step and path
w = [A, F, B, C]
ref = g(w, ["1/5", "9/10"])
for th in (0.12, 0.4, 0.6):
    check("step size theta = %.2f" % th, g(w, ["1/5", "9/10"], theta=th), ref)
# the straight path crosses the pole of F at t = 1/3; the detour passes above it
check("detour through a complex point = straight path, bow above",
      g(w, ["1/5", ("1/2", "1/4"), "9/10"]), g(w, ["1/5", "9/10"], bow="above"))
check("detour below = straight path, bow below", g(w, ["1/5", ("1/2", "-1/4"), "9/10"]), ref)
v1, r1 = G(w, ["1/5", "9/10"], radicands=rads, digits=D, guard_bits=64)
v2, r2 = G(w, ["1/5", "9/10"], radicands=rads, digits=D, guard_bits=256)
check("two working precisions", v1, v2)

# ------------------------------------------------------------------ 5. sign tracking, crossings
v, _ = G([root(0)], [1, (0, 1), -1, (0, -1), 1], radicands=[[0, 1]], digits=D)
check("loop around the branch point of sqrt(t): -4", v, acb(-4))
v, _ = G([root(0)], [-1, 1], radicands=[[0, 1]], digits=D, bow="below")
check("through a branch point, below: -2-2i", v, acb(-2, -2))
v, _ = G([root(0)], [-1, 1], radicands=[[0, 1]], digits=D, bow="above")
check("through a branch point, above: 2-2i", v, acb(2, -2))
vb, _ = G([comb(2, 0)], ["1/2", 3], radicands=[[5, 6, 1]], digits=D, bow="below")
va, _ = G([comb(2, 0)], ["1/2", 3], radicands=[[5, 6, 1]], digits=D, bow="above")
check("pole on the path: below - above = 2 pi i/sqrt(21)", vb - va, 2 * pi * I / acb(21).sqrt())

# ------------------------------------------------------------------ 6. FrobGGPL 0.2 values
old = {
    "W1": ([root(0), root(1)], ["1/2", 2], "0.04227690604638935949202366746112480", 1e-33),
    "W2": ([root(0), rat(-1), rat(0), root(1)], ["1/2", 2], "0.003416659465337141485648339679077981", 1e-35),
    "W3": ([comb(-1, 2), root(2)], [0, "1/2"], "0.01873867020805444853", 1e-18),
    "W4": ([comb(2, 2), rat(-1), root(2)], [0, "1/2"], "-0.00184334140746508567", 1e-19),
}
for name, (word, path, val, tol) in old.items():
    check("FrobGGPL 0.2 value of %s" % name, g(word, path), acb(val), tol=tol)

# ------------------------------------------------------------------ 7. a set of words at once
words = [[0, 1, 2], [1, 2], [3, 1, 2], [2, 2], [0, 3, 1, 2]]
letters = [A, B, C, H]
rows, idx = trie_rows(words)
res = evaluate(rads, letters, rows, ["1/5", "9/10"], digits=D)
for wd, i in zip(words, idx):
    check("word set, word %s" % (wd,), res.values[i], g([letters[k] for k in wd], ["1/5", "9/10"]))

# ------------------------------------------------------------------ 7b. rational letters: the
# division by linear factors (the fast path of the GPL letters) against closed forms and against
# the general series product
import frobint
L2, L3 = acb(2).log(), acb(3).log()
dbl = ker([1], [4, 4, 1])                         # 1/(t+2)^2
mix = ker([1, 1, 1], [12, 16, 7, 1])              # (1+t+t^2)/((t+2)^2 (t+3))
check("double pole: Int_0^1 dt/(t+2)^2 = 1/6", G([dbl], [0, 1], digits=D)[0], acb(1) / 6)
check("(1+t+t^2)/((t+2)^2 (t+3)): partial fractions", G([mix], [0, 1], digits=D)[0],
      7 * (2 * L2 - L3) + acb(1) / 2 - 6 * (L3 - L2))
fastwords = [([rat("-1/3"), rat(1), rat(0), rat("-1/5"), rat(2), rat(-1), rat(0), rat("-1/2")], [0, "9/10"]),
             ([rat("1/3"), rat(1), rat(0), rat("1/5"), rat(2)], [0, "9/10"]),
             ([mix, rat(0), dbl, rat("1/2,1/3"), mix], ["1/5", ("1/2", "1/2"), 3]),
             ([rat(1), mix, A, dbl, rat(0)], [0, "1/2"]),
             ([dbl, rat(-1), mix], [0, "inf"])]
for k, (wd, pth) in enumerate(fastwords):
    v1 = G(wd, pth, radicands=rads, digits=D)[0]
    frobint.FAST_RATIONAL = False
    v2 = G(wd, pth, radicands=rads, digits=D)[0]
    frobint.FAST_RATIONAL = True
    check("division by linear factors = series product, word %d" % (k + 1), v1, v2)

# ------------------------------------------------------------------ 8. inputs that are not
# binary fractions are read at the working precision of the evaluation, whatever the precision
# of the calling program is (here 53 bits): letters, exponents, system coefficients
hi = ctx.prec
ctx.prec = 53
v1, _ = G([rat("1/3,1/7")], [0, 1], digits=D)
v2, _ = G([rat(("1/3", "1/7"))], [0, 1], digits=D)
v3, _ = G([comb("1/3,1/7", 0)], [0, 1], radicands=[[1]], digits=D)
v4, _ = G([ker([1], [1], pows=[(0, "-2/3,1/7")])], [1, 2], radicands=[[0, 1]], digits=D)
res = evaluate([], [rat(-1)], system_rows([[["1/3,1/7"]]], 1, 3), [0, 1], digits=D)
v5, _ = G([ker([1], ["2,1/3", "1/7", 1])], [0, 1], digits=D)      # 1/(t^2 + t/7 + 2 + i/3)
ctx.prec = hi
a = acb(1) / 3 + acb(0, 1) / 7
e = acb(-2) / 3 + acb(0, 1) / 7
L = acb(2).log()
check("complex letter 1/3 + i/7: log(1 - 1/a)", v1, (1 - 1 / a).log())
check("the same letter given as a pair", v2, (1 - 1 / a).log())
check("the same letter in comb", v3, (1 - 1 / a).log())
check("complex exponent -2/3 + i/7 given as a token", v4, (((e + 1) * L).exp() - 1) / (e + 1))
w = acb(2) + acb(0, 1) / 3
b = acb(1) / 7
r1 = (-b + (b * b - 4 * w).sqrt()) / 2
r2 = (-b - (b * b - 4 * w).sqrt()) / 2
check("quadratic denominator with complex coefficients", v5, ((1 - 1 / r1).log() - (1 - 1 / r2).log()) / (r1 - r2))
for k in range(1, 4):
    check("system with the coefficient 1/3 + i/7, order %d" % k, res.values[k], (L * a) ** k / acb(k + 1).gamma())

print("\n%d tests, %d failures (digits %d)" % (ntest, nfail, D))
sys.exit(1 if nfail else 0)
