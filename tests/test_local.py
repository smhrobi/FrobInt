"""Atoms normalised at a singular base point (release 2.5): local=True.
  Matrix atom: column k is the solution whose coefficient of S^mu (log S)^0, projected onto the generalised eigenspace of
  the residue R0 for every eigenvalue mu, is the projection of column k of C; without resonance Y = H(S) S^R0 C with
  H(0) = 1.  Scalar atom: coefficients c_(x,j) of the Frobenius basis y_(x,j) = S^x log^j(S)/j! + ... (zero at the other
  basis positions).
  1. the K system in the basis (K, theta K): nilpotent residue at t = 0; Y = H t^R0 C against closed forms
     (y0 = (2/pi) K(t), y1 = (8 log 2/pi) K(t) - 2 K(1-t)), also with a general C, on a leg in the negative direction
     (log S = log|S| + i pi), continued over a corner with the engine's end values; the adjoint atom Z = (H t^R0)^-1.
  2. a resonant residue (the companion system (K, K'), eigenvalues 0 and -1): the columns y0 - y1/4 and y1.
  3. the operator theta^5 - t (theta + 1/2)^5 (5F4) in the basis (y, theta y, ..., theta^4 y): one Jordan block of size 5
     at its point of maximal unipotent monodromy t = 0; the first two columns of the normal form = y0 and y1.
  4. scalar atoms: the K equation and the 5F4 equation at t = 0 by their Frobenius coefficients; at a regular base.
  5. a nilpotent system based at the singular point: g = Phi h with Phi = H t^R0 and Psi = Phi^-1 (local atoms),
     dg = (A0 + eps c/(t+1)) g: g_n = (c log(1+t))^n/n! Phi v.
  6. failing controls: a planted coefficient; a local atom not at the base; a pole of order 2 (no normal form); a label
     that is not in the Frobenius basis.
usage: test_local.py [digits]"""
import common, sys, os, time, math
from fractions import Fraction as Fr
from math import comb as binom
from frobint import evaluate, ker, MatAtom
from flint import acb, arb, ctx

D = int(sys.argv[1]) if len(sys.argv) > 1 else 40
ctx.prec = int(3.33 * D) + 300
TOL = -D + 4
nfail = ntest = 0
T0 = time.time()


def reldiff(a, b):
    return common.log10abs(a - b) - max(0.0, common.log10abs(a), common.log10abs(b))


def flat(x):
    if isinstance(x, (list, tuple)):
        out = []
        for y in x:
            out.extend(flat(y))
        return out
    return [x]


def _report(name, ok, d):
    global nfail, ntest
    ntest += 1
    if not ok:
        nfail += 1
    print("%-4s %-76s 1e%.0f" % ("ok" if ok else "FAIL", name, d), flush=True)


def check(name, a, b, tol=None):
    tol = TOL if tol is None else tol
    d = max(reldiff(x, y) for x, y in zip(flat(a), flat(b)))
    _report(name, d <= tol, d)


def control(name, a, b, tol=None):
    tol = TOL if tol is None else tol
    d = max(reldiff(x, y) for x, y in zip(flat(a), flat(b)))
    _report("control: " + name, d > tol, d)


def raises(name, f):
    """a failing control by an exception: the engine must refuse"""
    try:
        f()
        _report("control: " + name, False, 0.0)
    except ValueError as e:
        print("     (%s)" % str(e)[:110])
        _report("control: " + name, True, 0.0)


def q(x):
    x = Fr(x)
    return arb(x.numerator) / x.denominator


def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), acb(0)) for j in range(len(B[0]))] for i in range(len(A))]


K = lambda m: m.elliptic_k()
E = lambda m: m.elliptic_e()
Kp = lambda m: (E(m) - (1 - m) * K(m)) / (2 * m * (1 - m))
PK = lambda m: 2 * (E(m) - (1 - m) * K(m))                      # a primitive of K
L2 = arb(2).log()
y0 = lambda m: 2 / arb.pi() * K(m)
y0p = lambda m: 2 / arb.pi() * Kp(m)
y1 = lambda m: 8 * L2 / arb.pi() * K(m) - 2 * K(1 - m)
y1p = lambda m: 8 * L2 / arb.pi() * Kp(m) + 2 * Kp(1 - m)
T1 = [0, 1, -1]                                                  # t (1 - t)
I2 = [[1, 0], [0, 1]]

# ============================================================================ 1. theta basis of K: nilpotent residue
print("--- 1. (K, theta K) at t = 0: residue ((0, 1), (0, 0)), normal form H t^R0 C", flush=True)
SYS_TK = [[[], [1, -1]], [[0, "1/4"], [0, 1]]]                    # theta Z = ((0, 1), (t/(4(1-t)), t/(1-t))) Z
Ynf = lambda m: [[y0(m), y1(m)], [m * y0p(m), m * y1p(m)]]
LK = [ker([1], [1], mats=[(0, 0, 0, 1)]), ker([1], [1], mats=[(0, 0, 1, 1)])]
rows2 = [[], [(0, [(0, 1)])], [(1, [(0, 1)])]]
x1 = acb(q("1/4"))
res = evaluate([], LK, rows2, [0, "1/4"], digits=D,
               mat=[MatAtom(SYS_TK, T1, 0, I2, local=True), MatAtom(SYS_TK, T1, 0, I2, adjoint=True, local=True)])
check("C = 1: Y(1/4) = ((y0, y1), (theta y0, theta y1))", res.matW[0], Ynf(x1))
check("adjoint, C = 1: Z(1/4) = Y^-1 = adj(Y) (1 - t)  (det Y = 1/(1 - t))", res.matW[1],
      [[(1 - x1) * Ynf(x1)[1][1], -(1 - x1) * Ynf(x1)[0][1]], [-(1 - x1) * Ynf(x1)[1][0], (1 - x1) * Ynf(x1)[0][0]]])
check("int_0^(1/4) y0 and y1 = closed forms", res.values[1:3],
      [2 / arb.pi() * (PK(x1) - PK(acb(0))), 8 * L2 / arb.pi() * (PK(x1) - PK(acb(0))) + 2 * (PK(1 - x1) - 2)])
Cg = [["2", "1/3"], ["-1/7", "5/2"]]
res = evaluate([], LK, rows2, [0, "1/4"], digits=D, mat=[MatAtom(SYS_TK, T1, 0, Cg, local=True)])
check("general C: Y(1/4) = H t^R0 C", res.matW[0], matmul(Ynf(x1), [[q(x) for x in row] for row in Cg]))
Cb = [["2", "1/3"], ["-1/7", "5/2"]]
Cb[1][0] = "-1000001/7000000"
res = evaluate([], LK, rows2, [0, "1/4"], digits=D, mat=[MatAtom(SYS_TK, T1, 0, Cb, local=True)])
control("a planted change of C is caught", res.matW[0], matmul(Ynf(x1), [[q(x) for x in row] for row in Cg]))
# the leg in the negative direction: log S = log|S| + i pi; y1 continued through the upper half plane
xm = acb(q("-1/4"))
up = acb(q("-1/4"), arb(10) ** (-(D + 40)))                     # -1/4 + i0 (K(1 - t) just below its cut)
res = evaluate([], LK, rows2, [0, "-1/4"], digits=D, mat=[MatAtom(SYS_TK, T1, 0, I2, local=True)])
check("leg to -1/4 (arg S = pi): Y = continuation through the upper half plane", res.matW[0], Ynf(up))
# continued over a corner with the engine's own end values: 0 -> 1/8 (local), 1/8 -> 1/4 (values)
ra = evaluate([], LK, rows2, [0, "1/8"], digits=D, mat=[MatAtom(SYS_TK, T1, 0, I2, local=True)])
rb = evaluate([], LK, rows2, ["1/8", "1/4"], digits=D, init=ra.values, mat=[MatAtom(SYS_TK, T1, "1/8", ra.matW[0])])
check("two legs 0 -> 1/8 -> 1/4 (local start, then res.matW): Y and the integrals", [rb.matW[0], rb.values[1:3]],
      [Ynf(x1), [2 / arb.pi() * (PK(x1) - PK(acb(0))), 8 * L2 / arb.pi() * (PK(x1) - PK(acb(0))) + 2 * (PK(1 - x1) - 2)]])

# ============================================================================ 2. resonant residue
print("--- 2. (K, K') at t = 0: residue ((0, 0), (1/4, -1)), eigenvalues 0 and -1 (resonant)", flush=True)
SYS_K = [[[], [0, 1, -1]], [["1/4"], [-1, 2]]]
res = evaluate([], LK, rows2, [0, "1/4"], digits=D, mat=[MatAtom(SYS_K, T1, 0, I2, local=True)])
check("C = 1: columns y0 - y1/4 (data (1, 1/4) - (0, 1)/4) and y1 (data (0, 1))", res.matW[0],
      [[y0(x1) - y1(x1) / 4, y1(x1)], [y0p(x1) - y1p(x1) / 4, y1p(x1)]])
res = evaluate([], LK[:1], rows2[:2], [0, "1/4"], digits=D, mat=[MatAtom(SYS_K, T1, 0, [["1"], ["1/4"]], local=True)])
check("C = (1, 1/4): the analytic solution y0 = (2/pi) K, and its integral", [res.matW[0], res.values[1]],
      [[[y0(x1)], [y0p(x1)]], 2 / arb.pi() * (PK(x1) - PK(acb(0)))])

# ============================================================================ 3. 5F4 at its MUM point
print("--- 3. theta^5 - t (theta + 1/2)^5 in the basis (theta^k y): one Jordan block of size 5 at t = 0", flush=True)
bk = [Fr(binom(5, k), 2 ** (5 - k)) for k in range(5)]


def tok(c):
    c = Fr(c)
    return str(c.numerator) if c.denominator == 1 else "%d/%d" % (c.numerator, c.denominator)


A5 = [[([1, -1] if j == i + 1 else []) for j in range(5)] for i in range(4)] + [[[0, tok(b)] for b in bk]]
ST = {(1, 1): 1, (2, 1): 1, (2, 2): 1, (3, 1): 1, (3, 2): 3, (3, 3): 1, (4, 1): 1, (4, 2): 7, (4, 3): 6, (4, 4): 1}


def hyp5(z, kmax):
    """y0 = sum c_n z^n, c_n = ((1/2)_n/n!)^5, y1 = y0 log z + sum d_n z^n and derivatives 0..kmax (principal log)"""
    nt = int((D + 30) * 2.31 / max(1e-9, -math.log(float(abs(z).mid())))) + 20
    c = arb(1)
    h = arb(0)
    d0 = [acb(0)] * (kmax + 1)
    g = [acb(0)] * (kmax + 1)
    for n in range(nt):
        for k in range(kmax + 1):
            if n >= k:
                f = arb(math.factorial(n) // math.factorial(n - k)) * (z ** (n - k) if n > k else acb(1))
                d0[k] += c * f
                g[k] += c * 5 * h * f
        c = c * ((arb(n) + arb(1) / 2) / (n + 1)) ** 5
        h = h + 1 / (arb(n) + arb(1) / 2) - arb(1) / (n + 1)
    lg = [z.log()] + [acb((-1) ** (m - 1) * math.factorial(m - 1)) / z ** m for m in range(1, kmax + 1)]
    d1 = [sum((binom(k, j) * d0[j] * lg[k - j] for j in range(k + 1)), acb(0)) + g[k] for k in range(kmax + 1)]
    return d0, d1


def thetas(z, der):
    """(y, theta y, ..., theta^4 y) from the derivatives y^(j)"""
    return [der[0]] + [sum((ST[(k, j)] * z ** j * der[j] for j in range(1, k + 1)), acb(0)) for k in range(1, 5)]


x5 = acb(q("1/5"))
d0, d1 = hyp5(x5, 4)
C52 = [[1 if i == j else 0 for j in range(2)] for i in range(5)]
res = evaluate([], LK, rows2, [0, "1/5"], digits=D, mat=[MatAtom(A5, T1, 0, C52, local=True)])
th0, th1 = thetas(x5, d0), thetas(x5, d1)
check("columns 1, 2 of H t^R0 = (theta^k y0), (theta^k y1) at 1/5", res.matW[0], [[th0[k], th1[k]] for k in range(5)],
      TOL + 3)
C52b = [[1 if i == j else 0 for j in range(2)] for i in range(5)]
C52b[2][1] = "1/1000000"
res = evaluate([], LK, rows2, [0, "1/5"], digits=D, mat=[MatAtom(A5, T1, 0, C52b, local=True)])
control("5F4: a planted coefficient of the log^2 solution is caught", res.matW[0],
        [[th0[k], th1[k]] for k in range(5)], TOL + 3)

# ============================================================================ 4. scalar atoms
print("--- 4. scalar atoms by their Frobenius coefficients", flush=True)
ODEK = [["-1/4"], [1, -2], [0, 1, -1]]
LH = [ker([1], [1], hols=[(0, 0, 1)]), ker([1], [1], hols=[(1, 0, 1)])]
res = evaluate([], LH, rows2, [0, "1/4"], digits=D, hol=[(ODEK, 0, {(0, 0): 1}, True), (ODEK, 0, [((0, 1), 1)], True)])
check("K equation at 0: y_(0,0) = y0, y_(0,1) = y1 (values and derivatives at 1/4)", res.holW,
      [[y0(x1), y0p(x1)], [y1(x1), y1p(x1)]])
check("K equation at 0: integrals of y0 and y1", res.values[1:3],
      [2 / arb.pi() * (PK(x1) - PK(acb(0))), 8 * L2 / arb.pi() * (PK(x1) - PK(acb(0))) + 2 * (PK(1 - x1) - 2)])
res = evaluate([], LH[:1], rows2[:2], [0, "1/4"], digits=D, hol=[dict(coeffs=ODEK, point=0, local=True,
                                                                        values={("0", 0): "3", ("0", 1): "-1/2"})])
check("K equation at 0: 3 y0 - y1/2 (string labels, dict form)", res.holW[0],
      [3 * y0(x1) - y1(x1) / 2, 3 * y0p(x1) - y1p(x1) / 2])
# the 5F4 equation in the derivative form: exponent 0 five times
Pj = []
STf = {(0, 0): 1, (5, 1): 1, (5, 2): 15, (5, 3): 25, (5, 4): 10, (5, 5): 1, **ST}
for j in range(6):
    aj = sum(Fr(binom(5, k), 2 ** (5 - k)) * STf.get((k, j), 0) for k in range(j, 6))
    Pj.append([tok(x) for x in [0] * j + [Fr(STf.get((5, j), 0)), -aj]])
res = evaluate([], LH, rows2, [0, "1/5"], digits=D, hol=[(Pj, 0, {(0, 0): 1}, True), (Pj, 0, {(0, 1): 1}, True)])
check("5F4 equation at 0: y_(0,0) = y0, y_(0,1) = y1 with 4 derivatives", res.holW, [d0, d1], TOL + 3)
res = evaluate([], LH[:1], rows2[:2], ["1/4", "1/2"], digits=D,
               hol=[(ODEK, "1/4", {(0, 0): K(x1), (1, 0): Kp(x1)}, True)])
check("at a regular base the labels (k, 0) give psi^(k) = k! c: K at 1/2", res.holW[0],
      [K(acb(q("1/2"))), Kp(acb(q("1/2")))])

# ============================================================================ 5. a system based at the singular point
print("--- 5. dg = (A0 + eps c/(t+1)) g based at t = 0: g = Phi h, Phi = H t^R0, Psi = Phi^-1", flush=True)
c3 = 3
letters = []
for a in range(2):
    for b in range(2):
        letters.append([(c3, [1], [1, 1], [], [], [(1, a, i, 1), (0, i, b, 1)]) for i in range(2)])
rows = [[], []] + [[(2 * a + b, [(2 * (n - 1) + b, 1)]) for b in range(2)] for n in range(1, 4) for a in range(2)]
v = [acb(q("1/2")), acb(q("-1/3"))]
res = evaluate([], letters, rows, [0, "1/4"], digits=D, init=v + [0] * 6,
               mat=[MatAtom(SYS_TK, T1, 0, I2, local=True), MatAtom(SYS_TK, T1, 0, I2, adjoint=True, local=True)])
Ph = res.matW[0]
g = [[sum((Ph[i][k] * res.values[2 * n + k] for k in range(2)), acb(0)) for i in range(2)] for n in range(4)]
Lg = c3 * (1 + x1).log()
gv = [sum((Ynf(x1)[i][k] * v[k] for k in range(2)), acb(0)) for i in range(2)]
check("g_0..g_3 at 1/4 = (3 log(1+t))^n/n! H t^R0 v", g, [[Lg ** n / math.factorial(n) * x for x in gv] for n in range(4)])

# ============================================================================ 6. refusals
print("--- 6. failing controls by refusal", flush=True)
raises("a local matrix atom given away from the base point is refused",
       lambda: evaluate([], LK, rows2, [0, "1/4"], digits=D, mat=[MatAtom(SYS_TK, T1, "1/8", I2, local=True)]))
SYS_U = [[[], [1, -1]], [[0, 0, 0, "1/4"], [0, 1]]]              # (K, t^2 K'): pole of order 2 at 0
raises("a local matrix atom at a pole of order 2 is refused (no normal form)",
       lambda: evaluate([], LK, rows2, [0, "1/4"], digits=D, mat=[MatAtom(SYS_U, [0, 0, 1, -1], 0, I2, local=True)]))
raises("a label that is not in the Frobenius basis is refused",
       lambda: evaluate([], LH[:1], rows2[:2], [0, "1/4"], digits=D, hol=[(ODEK, 0, {("1/2", 0): 1}, True)]))
raises("a local scalar atom at a regular base with a logarithm is refused",
       lambda: evaluate([], LH[:1], rows2[:2], ["1/4", "1/2"], digits=D, hol=[(ODEK, "1/4", {(0, 1): 1}, True)]))

print("local atoms: %d tests, %d failures (digits %d, %.1f s)" % (ntest, nfail, D, time.time() - T0))
sys.exit(1 if nfail else 0)
