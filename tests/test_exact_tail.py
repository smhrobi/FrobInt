"""States whose Taylor series is exact (a polynomial of low degree, e.g. a constant with an exactly vanishing row) in a
nilpotent system with a large scale, at high precision (release 2.3).  Before 2.3 the truncation tail of a regular step
counted the last three STORED coefficients; for a constant series that is its value, and a step was refused whenever
the value exceeded digits x scale: thousands of attempts, no convergence (found in the N3LO SIDIS canonical systems:
tiny boundary values next to values of size 1e9 at 60 digits).
Checks: values, number of steps; failing controls: a planted value is caught, and the pre-2.3 tail (emulated) fails."""
import common, sys, time, math
from frobint import evaluate, rat, Evaluator, acb_poly
from flint import acb, arb, ctx

D = int(sys.argv[1]) if len(sys.argv) > 1 else 60
ctx.prec = int(3.33 * D) + 200
nfail = 0; ntest = 0


def check(name, ok, info=''):
    global nfail, ntest
    ntest += 1
    if not ok: nfail += 1
    print("%-4s %-64s %s" % ("ok" if ok else "FAIL", name, info))


# states: 0 constant 1; 1 exactly 0; 2 <- 1/(t-3) * state 1 (exactly constant), tiny value; 3 <- 1e9 * 1/(t-3) * state 0
letters = [rat(3)]
rows = [[], [], [(0, [(1, 1)])], [(0, [(0, "1000000000")])]]
tiny = "1e-45"
init = [1, 0, tiny, 0]


def run():
    t0 = time.time()
    res = evaluate([], letters, rows, ["0", "1"], digits=D, init=init)
    return res, time.time() - t0


res, sec = run()
v = res.values
ref3 = arb(10) ** 9 * (arb(2) / 3).log()
d2 = float(abs(v[2] - acb(arb(tiny))).mid())
d3 = float(abs(v[3] - acb(ref3)).mid()) / float(abs(ref3).mid())
check("exact constant state keeps its value (60 digits)", d2 < 1e-45 * 10 ** (-D + 3), 'diff %.1e' % d2)
check("large state = 1e9 log(2/3)", d3 < 10 ** (-D + 3), 'rel diff %.1e' % d3)
check("few steps", len(res.steps) <= 8, '%d steps, %.2f s' % (len(res.steps), sec))
# failing control 1: a planted reference value must be caught by the same check
d2p = float(abs(v[2] - acb(arb("1.000000001e-45"))).mid())
check("control: planted reference caught", not (d2p < 1e-45 * 10 ** (-D + 3)), 'diff %.1e' % d2p)
# failing control 2: the pre-2.3 tail window (last three STORED coefficients), emulated on the same step
orig = Evaluator.step_regular


def old_tail(self, c, h, vec, rho, nmul=1, nforce=None):
    new, tail, holtay, N = orig(self, c, h, vec, rho, nmul, nforce)
    hf = abs(h); t = arb(0); ratio = abs(complex(h)) / rho
    for i, Y in enumerate(self.last_taylor):
        if not self.P.rows[i]: continue
        cs = Y.coeffs()
        for k in range(max(0, len(cs) - 3), len(cs)): t = t.max(abs(cs[k]) * hf ** k)
    return new, t / (1.0 - min(ratio, 0.999)), holtay, N


Evaluator.step_regular = old_tail
try:
    res2, sec2 = run()
    bad = len(res2.steps) > 8 or res2.log10_error > -D + 3
    check("control: the pre-2.3 tail fails (no convergence)", bad, '%d steps, log10 error %.1f, %.1f s' % (len(res2.steps), res2.log10_error, sec2))
finally:
    Evaluator.step_regular = orig
print("exact tail: %d tests, %d failures" % (ntest, nfail))
sys.exit(1 if nfail else 0)
