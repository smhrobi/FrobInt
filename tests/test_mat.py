"""Matrix atoms (release 2.4): kernels with the entries of the solution matrix Y of dY/dt = M(t) Y (M = A/d rational)
and of its inverse (adjoint atom, dZ/dt = -Z M).
  1. K, E and 2F1 as entries of their companion matrix atoms: transported values against arb; integrals against closed
     forms (also Legendre's relation, an entry to the power -2) and against the scalar holonomic atoms; end at the
     singular point t = 1 (logarithm), crossing it below and above, end at infinity.
  2. FrobIntSolve's examples of test_mma4.m with Phi and Psi = Phi^-1 and the nilpotent system h (g = Phi h):
     the elliptic 2x2 block (closed form) and the 3x3 system with roots and an eps^2 term (FrobIntSolve's values at
     60 digits in mat_ref_mma4.txt; test_mma10.m checks them against FrobIntSolve).
  3. a pole of order 2 (u = (K, t^2 K')): diagonal shearing; end at the pole, crossing it, base at it.
  4. two variables, flat connection A = dPh Ph^-1 + eps dL: straight line and two legs with a corner, continued with
     the engine's own end values (res.matW, res.values); closed form.
  5. base point at a singular point, the atom given at a point of the first leg.
  6. inputs that are not binary fractions, read at the working precision.
  6b. irrational exponents (Euler system t Y' = R Y, eigenvalues +-sqrt 2): crossing 0 below and above, end at 0;
     a scalar and a matrix atom in one problem, a quotient letter with a matrix atom entry.
  7. the per-chart cache: letters sharing (numerator, denominator) = the same letters without sharing.
  8. the operator theta^5 - t (theta + 1/2)^5 (5F4) as a 5x5 system in the derivative basis: a pole of order 5 at its
     point of maximal unipotent monodromy t = 0 (shearing; exponent 0 five times, one Jordan block, log^4): the analytic
     and the first logarithmic solution, crossing below and above, end and base at t = 0, closed forms.
Every group has a failing control: a planted change must be caught by the same check.
usage: test_mat.py [digits]"""
import common, sys, os, time, math
from fractions import Fraction as Fr
from frobint import evaluate, ker, rat, MatAtom
from flint import acb, arb, ctx, fmpq_poly, fmpq

D = int(sys.argv[1]) if len(sys.argv) > 1 else 40
ctx.prec = int(3.33 * D) + 300
TOL = -D + 4
HERE = os.path.dirname(os.path.abspath(__file__))
nfail = ntest = 0
T0 = time.time()


def reldiff(a, b):
    """log10 |a - b| relative to max(1, |a|, |b|)"""
    return common.log10abs(a - b) - max(0.0, common.log10abs(a), common.log10abs(b))


def _report(name, ok, d):
    global nfail, ntest
    ntest += 1
    if not ok:
        nfail += 1
    print("%-4s %-74s 1e%.0f" % ("ok" if ok else "FAIL", name, d), flush=True)


def check(name, a, b, tol=None):
    """a = b to 10^tol (relative to max(1, |a|, |b|)); lists are compared entry by entry"""
    tol = TOL if tol is None else tol
    if isinstance(a, (list, tuple)):
        d = max(reldiff(x, y) for x, y in zip(flat(a), flat(b)))
    else:
        d = reldiff(a, b)
    _report(name, d <= tol, d)
    return d <= tol


def control(name, a, b, tol=None):
    """a failing control: a and b must NOT agree to 10^tol"""
    tol = TOL if tol is None else tol
    if isinstance(a, (list, tuple)):
        d = max(reldiff(x, y) for x, y in zip(flat(a), flat(b)))
    else:
        d = reldiff(a, b)
    _report("control: " + name, d > tol, d)


def flat(x):
    if isinstance(x, (list, tuple)):
        out = []
        for y in x:
            out.extend(flat(y))
        return out
    return [x]


def q(x):
    x = Fr(x)
    return arb(x.numerator) / x.denominator


def tok(c):
    """fmpq or Fraction -> 'p/q'"""
    if isinstance(c, fmpq):
        c = Fr(int(c.p), int(c.q))
    c = Fr(c)
    return str(c.numerator) if c.denominator == 1 else "%d/%d" % (c.numerator, c.denominator)


def ptok(p):
    """fmpq_poly -> coefficient tokens (low -> high); [] for 0"""
    return [tok(c) for c in p.coeffs()]


def matvec(M, v):
    return [sum((M[i][k] * v[k] for k in range(len(v))), acb(0)) for i in range(len(M))]


def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), acb(0)) for j in range(len(B[0]))] for i in range(len(A))]


def ident(r):
    return [[acb(1) if i == j else acb(0) for j in range(r)] for i in range(r)]


def eps_below(x, side):
    """x -+ i0: a point just below (side = -1) or above (+1) the real axis"""
    return acb(q(x), side * arb(10) ** (-(D + 40)))


K = lambda m: m.elliptic_k()
E = lambda m: m.elliptic_e()
Kp = lambda m: (E(m) - (1 - m) * K(m)) / (2 * m * (1 - m))
Ep = lambda m: (E(m) - K(m)) / (2 * m)
PK = lambda m: 2 * (E(m) - (1 - m) * K(m))                      # a primitive of K
a_, b_, c_ = Fr(1, 3), Fr(1, 2), Fr(5, 4)
F = lambda z, da=0: z.hypgeom_2f1(acb(q(a_ + da)), acb(q(b_ + da)), acb(q(c_ + da)))
Fp = lambda z: acb(q(a_ * b_ / c_)) * F(z, 1)
PF = lambda z: acb(q((c_ - 1) / ((a_ - 1) * (b_ - 1)))) * z.hypgeom_2f1(acb(q(a_ - 1)), acb(q(b_ - 1)), acb(q(c_ - 1)))
T1 = [0, 1, -1]                                                 # t (1 - t)
SYS_K = [[[], [0, 1, -1]], [["1/4"], [-1, 2]]]                  # (K, K')' = SYS_K/T1 (K, K')
SYS_E = [[[], [0, 1, -1]], [["-1/4"], [-1, 1]]]
SYS_F = [[[], [0, 1, -1]], [[tok(a_ * b_)], [tok(-c_), tok(a_ + b_ + 1)]]]
ODE_K = [["-1/4"], [1, -2], [0, 1, -1]]
ODE_E = [["1/4"], [1, -1], [0, 1, -1]]
ODE_F = [[tok(-a_ * b_)], [tok(c_), tok(-(a_ + b_ + 1))], [0, 1, -1]]


def fundK(m):
    """the fundamental matrix ((K(t), K(1-t)), (K'(t), -K'(1-t))) at m"""
    return [[K(m), K(1 - m)], [Kp(m), -Kp(1 - m)]]


# ============================================================================ 1. K, E, 2F1
print("--- 1. K, E and 2F1 as matrix atoms", flush=True)
t0 = acb(q("1/4"))
mats = lambda pt: [(SYS_K, T1, pt, fundK(acb(q(pt)))),
                   (SYS_E, T1, pt, [[E(acb(q(pt)))], [Ep(acb(q(pt)))]]),
                   (SYS_F, T1, pt, [[F(acb(q(pt)))], [Fp(acb(q(pt)))]])]
hols = lambda pt: [(ODE_K, pt, [K(acb(q(pt))), Kp(acb(q(pt)))]), (ODE_E, pt, [E(acb(q(pt))), Ep(acb(q(pt)))]),
                   (ODE_F, pt, [F(acb(q(pt))), Fp(acb(q(pt)))]),
                   (ODE_K, pt, [K(1 - acb(q(pt))), -Kp(1 - acb(q(pt)))])]
# letters: the same kernels with matrix atoms (M) and with scalar atoms (H)
LM = {"K": ker([1], [1], mats=[(0, 0, 0, 1)]), "E": ker([1], [1], mats=[(1, 0, 0, 1)]),
      "F": ker([1], [1], mats=[(2, 0, 0, 1)]), "Kc": ker([1], [1], mats=[(0, 0, 1, 1)]),
      "leg": ker([1], T1, mats=[(0, 0, 0, -2)]), "KE": ker([1], [2, 1], mats=[(0, 0, 0, 1), (1, 0, 0, 1)]),
      "Kp": ker([1], [1], mats=[(0, 1, 0, 1)]), "-1": rat(-1), "-2": rat(-2)}
LH = {"K": ker([1], [1], hols=[(0, 0, 1)]), "E": ker([1], [1], hols=[(1, 0, 1)]),
      "F": ker([1], [1], hols=[(2, 0, 1)]), "Kc": ker([1], [1], hols=[(3, 0, 1)]),
      "leg": ker([1], T1, hols=[(0, 0, -2)]), "KE": ker([1], [2, 1], hols=[(0, 0, 1), (1, 0, 1)]),
      "Kp": ker([1], [1], hols=[(0, 1, 1)]), "-1": rat(-1), "-2": rat(-2)}
NAMES = list(LM)


def words(ws, path, kind, pt, digits=None, **kw):
    """values of the words (tuples of names) with matrix (kind 'M') or scalar (kind 'H') atoms, and the result"""
    from frobint import trie_rows
    idx = {n: i for i, n in enumerate(NAMES)}
    rows, wi = trie_rows([tuple(idx[a] for a in w) for w in ws])
    lets = [LM[n] for n in NAMES] if kind == "M" else [LH[n] for n in NAMES]
    if kind == "M":
        res = evaluate([], lets, rows, path, digits=digits or D, mat=mats(pt), **kw)
    else:
        res = evaluate([], lets, rows, path, digits=digits or D, hol=hols(pt), **kw)
    return [res.values[i] for i in wi], res


WS = [("K",), ("F",), ("leg",), ("E", "K"), ("KE", "-2", "F"), ("Kc", "-1"), ("Kp",), ("F", "E", "K")]
t1 = acb(q("2/3"))
vm, rm = words(WS, ["1/4", "2/3"], "M", "1/4")
vh, rh = words(WS, ["1/4", "2/3"], "H", "1/4")
check("regular path: transported K atom = ((K, K(1-t)), (K', -K'(1-t))) at 2/3", rm.matW[0], fundK(t1))
check("regular path: transported E and 2F1 atoms at 2/3", rm.matW[1] + rm.matW[2], [[E(t1)], [Ep(t1)], [F(t1)], [Fp(t1)]])
check("regular path: int K = 2 (E - (1-t) K)", vm[0], PK(t1) - PK(t0))
check("regular path: int 2F1 = closed form", vm[1], PF(t1) - PF(t0))
check("regular path: int dt/(t (1-t) K^2) = -(4/pi) K(1-t)/K(t) (Legendre)", vm[2],
      -4 / arb.pi() * (K(1 - t1) / K(t1) - K(1 - t0) / K(t0)))
check("regular path: int K' = K(t1) - K(t0)", vm[6], K(t1) - K(t0))
check("regular path: 8 words, matrix atoms = scalar atoms", vm, vh)
control("a planted change of the K atom at the base is caught",
        words([("K",)], ["1/4", "2/3"], "M", "1/4")[0][0], PK(t1) - PK(t0) + arb(10) ** (-D + 8))
# the end at the singular point t = 1 (logarithm of K) and crossing it
vm, rm = words(WS[:2] + WS[3:4] + WS[5:7], ["1/4", 1], "M", "1/4")
vh, rh = words(WS[:2] + WS[3:4] + WS[5:7], ["1/4", 1], "H", "1/4")
check("end at t = 1: int K = 2 E(1) - 2 (E - (1-t) K)(1/4)", vm[0], 2 - PK(t0))
check("end at t = 1: int 2F1 = closed form", vm[1], PF(acb(1)) - PF(t0))
check("end at t = 1: 5 words, matrix atoms = scalar atoms (regularised values)", vm, vh)
for side, bow in ((-1, "below"), (1, "above")):
    t2 = eps_below(2, side)
    WX = [("K",), ("F",), ("Kc",), ("E", "K"), ("Kc", "-1"), ("Kp",)]
    vm, rm = words(WX, ["1/4", 2], "M", "1/4", bow=bow)
    vh, rh = words(WX, ["1/4", 2], "H", "1/4", bow=bow)
    check("crossing t = 1 %s: int K = closed form at 2 %s i0" % (bow, "-" if side < 0 else "+"), vm[0], PK(t2) - PK(t0))
    check("crossing t = 1 %s: int 2F1 = closed form" % bow, vm[1], PF(t2) - PF(t0))
    check("crossing t = 1 %s: K atom at 2 = fundamental matrix at 2 %s i0" % (bow, "-" if side < 0 else "+"),
          rm.matW[0], fundK(t2))
    check("crossing t = 1 %s: 6 words, matrix atoms = scalar atoms" % bow, vm, vh)
    if side < 0:
        tb = vm[0]
    else:
        control("crossing above differs from crossing below", vm[0], tb)
# end at infinity: int K(t)/t^2 from 1/4 (crossing t = 1)
LM["K/t2"] = ker([1], [0, 0, 1], mats=[(0, 0, 0, 1)]); LH["K/t2"] = ker([1], [0, 0, 1], hols=[(0, 0, 1)])
NAMES = list(LM)
vm, rm = words([("K/t2",), ("K/t2", "-1")], ["1/4", "inf"], "M", "1/4")
vh, rh = words([("K/t2",), ("K/t2", "-1")], ["1/4", "inf"], "H", "1/4")
check("end at infinity: int K(t)/t^2 and a word of weight 2, matrix = scalar atoms", vm, vh)

# ============================================================================ 2. FrobIntSolve's examples
print("--- 2. FrobIntSolve's examples of test_mma4.m: g = Phi h, Phi' = A0 Phi, Psi' = -Psi A0", flush=True)
ref = {}
for line in open(os.path.join(HERE, "mat_ref_mma4.txt")):
    p = line.split()
    if len(p) == 5:
        ref[(p[0], int(p[1]), int(p[2]))] = acb(q(p[3]), q(p[4]))
TOLREF = max(TOL, -55)                                          # the stored values have 60 digits


def solve_system(A, d, rads, Bq, g0, path, order, adjoint_psi=True):
    """g = sum eps^n g_n with dg = (A/d + eps B1 + eps^2 B2 + ...) g: Phi, Psi matrix atoms, h nilpotent.
    Bq[q-1][i][j] = list of terms (coef, numc, denc, pows) of the entry (i, j) of B_q.  Returns g_n at the end, res."""
    r = len(A)
    letters = []
    lid = {}
    for qq, B in enumerate(Bq, start=1):
        for a in range(r):
            for b in range(r):
                terms = []
                for i in range(r):
                    for j in range(r):
                        for (cf, nc, dc, pw) in B[i][j]:
                            terms.append((cf, nc, dc, pw, [], [(1, a, i, 1), (0, j, b, 1)]))
                if terms:
                    lid[(qq, a, b)] = len(letters)
                    letters.append(terms)
    rows = []
    for n in range(order + 1):
        for a in range(r):
            row = []
            for qq in range(1, len(Bq) + 1):
                if n - qq < 0:
                    continue
                for b in range(r):
                    if (qq, a, b) in lid:
                        row.append((lid[(qq, a, b)], [((n - qq) * r + b, 1)]))
            rows.append(row if n > 0 else [])
    init = list(g0) + [0] * (r * order)
    mat = [MatAtom(A, d, path[0], ident(r)), MatAtom(A, d, path[0], ident(r), adjoint=adjoint_psi)]
    res = evaluate(rads, letters, rows, path, digits=D, mat=mat, init=init)
    Phi = res.matW[0]
    g = [matvec(Phi, res.values[n * r:(n + 1) * r]) for n in range(order + 1)]
    return g, res


# (a) the elliptic block with the scalar eps part c/(t+1)
c3 = 3
B1 = [[[(c3, [1], [1, 1], [])], []], [[], [(c3, [1], [1, 1], [])]]]
g0 = [K(t0), Kp(t0)]
g, res = solve_system(SYS_K, T1, [], [B1], g0, ["1/4", "2/3"], 4)
L = c3 * ((1 + t1) / (1 + t0)).log()
closed = [[L ** n / math.factorial(n) * K(t1), L ** n / math.factorial(n) * Kp(t1)] for n in range(5)]
check("2x2 elliptic block, orders 0..4: closed form", g, closed)
check("2x2 elliptic block, orders 0..4: FrobIntSolve's values", g, [[ref[("e2", n, a)] for a in range(2)] for n in range(5)],
      TOLREF)
Ps, Ph = res.matW[1], res.matW[0]
check("2x2 elliptic block: Psi Phi = 1 at the end", matmul(Ps, Ph), ident(2))
gbad, _ = solve_system(SYS_K, T1, [], [B1], g0, ["1/4", "2/3"], 2, adjoint_psi=False)
control("Psi as a plain (not adjoint) atom fails", gbad[1:], closed[1:3])
# (b) the 3x3 system with roots in B1 and an eps^2 term
tp = fmpq_poly([0, 1])
lin = lambda a: tp - a                                          # t - a
den3 = tp * lin(-2) * lin(3) * lin(-1) * lin(-4)
B0 = [[(1, lin(-2)), (1, tp), None], [(2, lin(3)), (1, lin(-1)), (1, fmpq_poly([1]))],
      [(tp, lin(-4)), None, (Fr(-1, 2), tp)]]
cpoly = lambda x: x if isinstance(x, fmpq_poly) else fmpq_poly([fmpq(Fr(x).numerator, Fr(x).denominator)])
A3 = [[ptok(cpoly(e[0]) * (den3 // e[1])) if e else [] for e in row] for row in B0]
R1, R2 = 0, 1                                                   # radicands t + 1 and t (t + 4)
B31 = [[[(1, [1], [0, 1], [])], [], [(1, [1], [1, 1], [])]],
       [[(1, [1], [1], [(R1, "-1/2")])], [(2, [1], [2, 1], [])], []],
       [[(1, [1], [1], [])], [(1, [1], [-3, 1], [])], [(1, [1], [1], [(R2, "-1/2")])]]]
B32 = [[[], [(1, [1], [5, 1], [])], []], [[], [], [(1, [1], [0, 1], [])]], [[(1, [1], [1, 1], [])], [], []]]
g, res = solve_system(A3, ptok(den3), [[1, 1], [0, 4, 1]], [B31, B32], [1, -2, "1/2"], ["1/2", 2], 6)
check("3x3 system with roots and eps^2, orders 0..6: FrobIntSolve's values", g,
      [[ref[("e3", n, a)] for a in range(3)] for n in range(7)], TOLREF)
check("3x3 system: Psi Phi = 1 at the end", matmul(res.matW[1], res.matW[0]), ident(3))
B32b = [[[], [(1, [1], [5, 1], [])], []], [[], [], [(1, [1], [0, 1], [])]], [[(1, [1], [2, 1], [])], [], []]]
g2, _ = solve_system(A3, ptok(den3), [[1, 1], [0, 4, 1]], [B31, B32b], [1, -2, "1/2"], ["1/2", 2], 3)
control("3x3 system: a planted change of B2 (1/(t+1) -> 1/(t+2)) is caught", g2[2:4],
        [[ref[("e3", n, a)] for a in range(3)] for n in range(2, 4)], TOLREF)

# ============================================================================ 3. a pole of order 2
print("--- 3. a pole of order 2: u = (K, t^2 K'), diagonal shearing", flush=True)
SYS_U = [[[], [1, -1]], [[0, 0, 0, "1/4"], [0, 1]]]
D_U = [0, 0, 1, -1]                                              # t^2 (1 - t)
uval = lambda m: [[K(m)], [m * m * Kp(m)]]
LU = [ker([1], [1], mats=[(0, 0, 0, 1)]), ker([1], [0, 0, 1], mats=[(0, 1, 0, 1)]), rat(0), rat(-1)]


def evu(rows, path, pt, vals=None, **kw):
    return evaluate([], LU, rows, path, digits=D, mat=[(SYS_U, D_U, pt, vals or uval(acb(q(pt))))], **kw)


rowsU = [[], [(0, [(0, 1)])], [(1, [(0, 1)])], [(3, [(1, 1)])]]  # int K, int K', int K * int 1/(t+1)
res = evu(rowsU, ["1/4", 0], "1/4")
check("end at the double pole t = 0: int K = -2 (E - (1-t) K)(1/4)", res.values[1], -PK(t0))
check("end at the double pole t = 0: int K' = pi/2 - K(1/4)", res.values[2], arb.pi() / 2 - K(t0))
tm = acb(q("-1/4"))
res = evu(rowsU, ["1/4", "-1/4"], "1/4")
check("crossing t = 0: int K = closed form", res.values[1], PK(tm) - PK(t0))
check("crossing t = 0: atom at -1/4 = (K, t^2 K')", res.matW[0], uval(tm))
resK = evaluate([], [LM["K"], LM["-1"]], [[], [(0, [(0, 1)])], [(1, [(1, 1)])]], ["1/4", "-1/4"], digits=D,
                mat=mats("1/4"))
check("crossing t = 0: word (K, -1), sheared atom = 2x2 K atom", res.values[3], resK.values[2])
res = evu(rowsU, ["1/4", "-1/4"], "1/4", vals=[[K(t0) * (1 + arb(10) ** (-D + 8))], [t0 * t0 * Kp(t0)]])
control("crossing t = 0: a planted change of the atom's start is caught", res.values[1], PK(tm) - PK(t0))
res = evu(rowsU, [0, "2/5"], "1/8")
check("base at the double pole t = 0 (atom given at 1/8): int K", res.values[1], PK(acb(q("2/5"))) - PK(acb(0)))

# ============================================================================ 4. two variables, a corner
print("--- 4. two variables: flat connection dPh Ph^-1 + eps dL, straight line and a corner", flush=True)
P0, CORNER, P1 = (Fr(1, 3), Fr(1, 2)), (Fr(1), Fr(1, 3)), (Fr(3, 2), Fr(2))


def Ph_xy(x, y):
    return [[1 + x * y, x], [y * y, 1 + x * x]]


def piece(p, qp, Phi0, Psi0, h0, logs0=None):
    """the piece p -> qp in t = 0 -> 1: atoms Phi (dPhi = Ph' Ph^-1 Phi) and Psi, h_n' = Psi L' Phi h_(n-1)"""
    X = fmpq_poly([fmpq(p[0].numerator, p[0].denominator), fmpq((qp[0] - p[0]).numerator, (qp[0] - p[0]).denominator)])
    Y = fmpq_poly([fmpq(p[1].numerator, p[1].denominator), fmpq((qp[1] - p[1]).numerator, (qp[1] - p[1]).denominator)])
    Ph = Ph_xy(X, Y)
    det = Ph[0][0] * Ph[1][1] - Ph[0][1] * Ph[1][0]
    adj = [[Ph[1][1], -Ph[0][1]], [-Ph[1][0], Ph[0][0]]]
    dPh = [[e.derivative() for e in row] for row in Ph]
    A = [[ptok(dPh[i][0] * adj[0][j] + dPh[i][1] * adj[1][j]) for j in range(2)] for i in range(2)]
    f = (1 + X * Y) * (X + Y * Y)
    letters = []
    for a in range(2):
        for b in range(2):
            letters.append([(1, ptok(f.derivative()), ptok(f), [], [], [(1, a, i, 1), (0, i, b, 1)]) for i in range(2)])
    rows = [[], []] + [[(2 * a + b, [(2 * (n - 1) + b, 1)]) for b in range(2)] for n in range(1, 4) for a in range(2)]
    return evaluate([], letters, rows, ["0", "1"], digits=D, init=h0,
                    mat=[(A, ptok(det), "0", Phi0), (A, ptok(det), "0", Psi0, True)])


gv = [acb(1), acb(3)]
qa = lambda p: [[acb(q(x)) for x in row] for row in Ph_xy(Fr(p[0]), Fr(p[1]))]
Lf = lambda p: ((1 + q(p[0]) * q(p[1])) * (q(p[0]) + q(p[1]) ** 2)).log()
M0 = qa(P0)
det0 = M0[0][0] * M0[1][1] - M0[0][1] * M0[1][0]
M0inv = [[M0[1][1] / det0, -M0[0][1] / det0], [-M0[1][0] / det0, M0[0][0] / det0]]
base = matvec(matmul(qa(P1), M0inv), gv)
dL = Lf(P1) - Lf(P0)
closed = [[dL ** n / math.factorial(n) * x for x in base] for n in range(4)]
h0 = gv + [acb(0)] * 6
r1 = piece(P0, P1, ident(2), ident(2), h0)
g = [matvec(r1.matW[0], r1.values[2 * n:2 * n + 2]) for n in range(4)]
check("straight line: g_0..g_3 = closed form", g, closed)
ra = piece(P0, CORNER, ident(2), ident(2), h0)
rb = piece(CORNER, P1, ra.matW[0], ra.matW[1], ra.values)
g2 = [matvec(rb.matW[0], rb.values[2 * n:2 * n + 2]) for n in range(4)]
check("two legs with a corner (atoms continued with res.matW): closed form", g2, closed)
check("two legs with a corner: Psi Phi = 1 at the end", matmul(rb.matW[1], rb.matW[0]), ident(2))
rc = piece(CORNER, P1, ident(2), ident(2), ra.values)
control("restarting the atoms at the corner (not continued) fails",
        [matvec(rc.matW[0], rc.values[2 * n:2 * n + 2]) for n in range(4)], closed)

# ============================================================================ 5. base at a singular point
print("--- 5. base point at a singular point, atom given on the first leg", flush=True)
x5 = acb(q("2/5"))
for pt in ("1/8", "1/5"):
    vm, rm = words([("K",), ("Kc",), ("K", "-1")], [0, "2/5"], "M", pt)
    vh, rh = words([("K",), ("Kc",), ("K", "-1")], [0, "2/5"], "H", pt)
    check("base t = 0, atom given at %s: int K = closed form" % pt, vm[0], PK(x5) - PK(acb(0)))
    check("base t = 0, atom given at %s: 3 words (K(1-t) has a log at 0), matrix = scalar" % pt, vm, vh)
from frobint import trie_rows
rows5, wi5 = trie_rows([(NAMES.index("K"),)])
bad = evaluate([], [LM[n] for n in NAMES], rows5, [0, "2/5"], digits=D,
               mat=[(SYS_K, T1, "1/8", [[K(acb(q("1/8"))) * (1 + arb(10) ** (-D + 8)), K(1 - acb(q("1/8")))],
                                        [Kp(acb(q("1/8"))), -Kp(1 - acb(q("1/8")))]])] + mats("1/8")[1:])
control("base t = 0: a planted change of the atom at 1/8 is caught", bad.values[wi5[0]], PK(x5) - PK(acb(0)))

# ============================================================================ 6. inputs that are not binary fractions
print("--- 6. inputs that are not binary fractions", flush=True)
# the 2F1 system with a = 1/3 and start 1/3: tokens are read at the working precision
x6 = acb(q("1/3"))
LF = [ker([1], [1], mats=[(0, 0, 0, 1)])]
at = MatAtom(SYS_F, T1, "1/3", [[F(x6)], [Fp(x6)]])          # made before the evaluation: kept as tokens
res = evaluate([], LF, [[], [(0, [(0, 1)])]], ["1/3", "5/7"], digits=D, mat=[at])
check("2F1(1/3, 1/2; 5/4) from 1/3 to 5/7: int = closed form", res.values[1], PF(acb(q("5/7"))) - PF(x6))
check("   the same atom object used a second time", evaluate([], LF, [[], [(0, [(0, 1)])]], ["1/3", "5/7"], digits=D,
                                                          mat=[at]).values[1], PF(acb(q("5/7"))) - PF(x6))
old = ctx.prec
ctx.prec = 53                                                    # 1/6 read at 53 bits: a wrong system
low = [[[], [0, 1, -1]], [[acb(1) / 6], [acb(-5) / 4, acb(11) / 6]]]
ctx.prec = old
res = evaluate([], LF, [[], [(0, [(0, 1)])]], ["1/3", "5/7"], digits=D, mat=[(low, T1, "1/3", [[F(x6)], [Fp(x6)]])])
if D > 20:
    control("coefficients read at 53 bits fail", res.values[1], PF(acb(q("5/7"))) - PF(x6))

# ============================================================================ 6b. irrational exponents, mixed atoms
print("--- 6b. irrational exponents (Euler system t Y' = R Y, eigenvalues +-sqrt 2); scalar and matrix atoms together",
      flush=True)
# Y = t^R = exp(R log t), R = ((0, 1), (2, 0)); Y[0][0] = (t^s + t^-s)/2, s = sqrt 2.  From 1 to -1 with "below"
# (the path moved by -i0 times its direction -1, i.e. upwards): log(-1) = +i pi
s2 = arb(2).sqrt()
REUL = [[[], [1]], [[2], []]]
LE = [ker([1], [1], mats=[(0, 0, 0, 1)]), ker([1], [1], mats=[(0, 1, 0, 1)])]
for bow, lg in (("below", acb(0, arb.pi())), ("above", acb(0, -arb.pi()))):
    res = evaluate([], LE, [[], [(0, [(0, 1)])], [(1, [(0, 1)])]], [1, -1], digits=D, bow=bow,
                   mat=[(REUL, [0, 1], 1, ident(2))])
    Y = lambda L: [[((s2 * L).exp() + (-s2 * L).exp()) / 2, ((s2 * L).exp() - (-s2 * L).exp()) / (2 * s2)],
                   [s2 * ((s2 * L).exp() - (-s2 * L).exp()) / 2, ((s2 * L).exp() + (-s2 * L).exp()) / 2]]
    prim = lambda L: (((1 + s2) * L).exp() / (1 + s2) + ((1 - s2) * L).exp() / (1 - s2)) / 2
    check("crossing 0 %s, exponents +-sqrt 2: atom at -1 = exp(R log(-1))" % bow, res.matW[0], Y(lg))
    check("crossing 0 %s: int Y[0][0] = closed form" % bow, res.values[1], prim(lg) - prim(acb(0)))
    if bow == "below":
        vb = res.values[1]
    else:
        control("crossing 0 above differs from below (exponents +-sqrt 2)", res.values[1], vb)
res = evaluate([], LE, [[], [(0, [(0, 1)])]], [1, 0], digits=D, mat=[(REUL, [0, 1], 1, ident(2))])
check("end at 0, exponents +-sqrt 2: int_1^0 Y[0][0] (regularised)", res.values[1], -prim(acb(0)))
# a problem with a scalar atom (E) and a matrix atom (K) together; a quotient K/(1 + K) with a matrix atom entry
LX = [ker([1], [1], mats=[(0, 0, 0, 1)]), ker([1], [1], hols=[(0, 0, 1)]),
      ("Q", ker([1], [1], mats=[(0, 0, 0, 1)]), ker([1], [1]) + ker([1], [1], mats=[(0, 0, 0, 1)]))]
LY = [ker([1], [1], hols=[(1, 0, 1)]), ker([1], [1], hols=[(0, 0, 1)]),
      ("Q", ker([1], [1], hols=[(1, 0, 1)]), ker([1], [1]) + ker([1], [1], hols=[(1, 0, 1)]))]
rowsX = [[], [(0, [(0, 1)])], [(1, [(1, 1)])], [(2, [(2, 1)])]]
for path in (["1/4", "2/3"], ["1/4", ("1/2", "-1/3"), "3/4"]):
    rx = evaluate([], LX, rowsX, path, digits=D, mat=mats("1/4")[:1], hol=hols("1/4")[1:2])
    ry = evaluate([], LY, rowsX, path, digits=D, hol=hols("1/4")[1:2] + hols("1/4")[0:1])
    check("scalar (E) and matrix (K) atoms together, quotient K/(1+K), path %s" % "->".join(map(str, path)),
          rx.values, ry.values)

# ============================================================================ 8. a point of maximal unipotent monodromy
print("--- 8. 5F4 (1/2,...; 1,...; t): pole of order 5 in the derivative basis, exponent 0 five times, log^4", flush=True)
# L = theta^5 - t (theta + 1/2)^5 = sum_j P_j(t) D^j; Y = (y, y', ..., y''''), dY/dt = A/d Y with d = P_5 = t^5 (1 - t)
from math import comb as binom
ST = {(0, 0): 1, (1, 1): 1, (2, 1): 1, (2, 2): 1, (3, 1): 1, (3, 2): 3, (3, 3): 1, (4, 1): 1, (4, 2): 7, (4, 3): 6,
      (4, 4): 1, (5, 1): 1, (5, 2): 15, (5, 3): 25, (5, 4): 10, (5, 5): 1}             # Stirling numbers S(k, j)
Pj = []
for j in range(6):
    aj = sum(Fr(binom(5, k), 2 ** (5 - k)) * ST.get((k, j), 0) for k in range(j, 6))
    Pj.append([0] * j + [Fr(ST.get((5, j), 0)), -aj])                                 # t^j (S(5, j) - t a_j)
D5 = [tok(x) for x in Pj[5]]
A5 = [[([tok(x) for x in Pj[5]] if k == i + 1 else []) for k in range(5)] for i in range(4)]
A5.append([[tok(-x) for x in Pj[j]] for j in range(5)])
ODE5 = [[tok(x) for x in Pj[j]] for j in range(6)]


def hyp5(z, kmax):
    """(y0, y1) and their derivatives 0..kmax at z: y0 = sum c_n z^n, c_n = ((1/2)_n/n!)^5; y1 = y0 log z + sum d_n z^n,
    d_n = c_n 5 sum_{k<n} (1/(1/2+k) - 1/(1+k)), log z principal"""
    nt = int((D + 30) * 2.31 / max(1e-9, -math.log(float(abs(z).mid())))) + 20
    c = arb(1)
    h = arb(0)
    y0 = [acb(0)] * (kmax + 1)
    g = [acb(0)] * (kmax + 1)
    for n in range(nt):
        for k in range(kmax + 1):
            if n >= k:
                f = arb(math.factorial(n) // math.factorial(n - k)) * (z ** (n - k) if n > k else acb(1))
                y0[k] += c * f
                g[k] += c * 5 * h * f
        c = c * ((arb(n) + arb(1) / 2) / (n + 1)) ** 5
        h = h + 1 / (arb(n) + arb(1) / 2) - arb(1) / (n + 1)
    lg = [z.log()] + [acb((-1) ** (m - 1) * math.factorial(m - 1)) / z ** m for m in range(1, kmax + 1)]
    y1 = [sum((binom(k, j) * y0[j] * lg[k - j] for j in range(k + 1)), acb(0)) + g[k] for k in range(kmax + 1)]
    return y0, y1, g


def hyp5_int(z):
    """int_0^z y0 dt and int_0^z y1 dt (log principal)"""
    nt = int((D + 30) * 2.31 / max(1e-9, -math.log(float(abs(z).mid())))) + 20
    c = arb(1)
    h = arb(0)
    i0 = acb(0)
    i1 = acb(0)
    lz = z.log()
    for n in range(nt):
        zn = z ** (n + 1)
        i0 += c * zn / (n + 1)
        i1 += c * zn * (lz / (n + 1) - arb(1) / (n + 1) ** 2) + c * 5 * h * zn / (n + 1)
        c = c * ((arb(n) + arb(1) / 2) / (n + 1)) ** 5
        h = h + 1 / (arb(n) + arb(1) / 2) - arb(1) / (n + 1)
    return i0, i1


z8 = acb(q("1/8"))
y0a, y1a, ga = hyp5(z8, 4)
start5 = [[y0a[k], y1a[k]] for k in range(5)]
L5 = [ker([1], [1], mats=[(0, 0, 0, 1)]), ker([1], [1], mats=[(0, 0, 1, 1)])]
rows5 = [[], [(0, [(0, 1)])], [(1, [(0, 1)])]]
I0a, I1a = hyp5_int(z8)
zm = acb(q("-1/8"))
for bow, side in (("below", 1), ("above", -1)):
    # direction -1: "below" moves the path upwards, log(-1/8) = log(1/8) + i pi
    res = evaluate([], L5, rows5, ["1/8", "-1/8"], digits=D, bow=bow, mat=[(A5, D5, "1/8", start5)])
    lgm = z8.log() + side * acb(0, arb.pi())
    y0m, _, gm = hyp5(zm, 4)
    lgd = [lgm] + [acb((-1) ** (m - 1) * math.factorial(m - 1)) / zm ** m for m in range(1, 5)]
    y1m = [sum((binom(k, j) * y0m[j] * lgd[k - j] for j in range(k + 1)), acb(0)) + gm[k] for k in range(5)]
    check("crossing the MUM point %s: atom at -1/8 = (y0, y1 continued) and derivatives" % bow,
          res.matW[0], [[y0m[k], y1m[k]] for k in range(5)], TOL + 3)
    I0m, I1m = hyp5_int(zm)
    I1m = I1m + (side - 1) * acb(0, arb.pi()) * I0m            # continued log = principal log + (side - 1) i pi
    check("crossing the MUM point %s: int y0 and int y1 = closed forms" % bow, res.values[1:3],
          [I0m - I0a, I1m - I1a], TOL + 3)
    if bow == "below":
        vb5 = res.values[2]
    else:
        control("MUM point: crossing above differs from below (log solution)", res.values[2], vb5)
res = evaluate([], L5, rows5, ["1/8", 0], digits=D, mat=[(A5, D5, "1/8", start5)])
check("end at the MUM point: int_(1/8)^0 y0 and y1 = closed forms", res.values[1:3], [-I0a, -I1a], TOL + 3)
res = evaluate([], L5, rows5, [0, "1/5"], digits=D, mat=[(A5, D5, "1/8", start5)])
check("base at the MUM point (atom given at 1/8): int_0^(1/5) y0, y1 = closed forms", res.values[1:3],
      list(hyp5_int(acb(q("1/5")))), TOL + 3)
res = evaluate([], [ker([1], [1], hols=[(0, 0, 1)])], [[], [(0, [(0, 1)])]], ["1/8", "-1/8"], digits=D,
               hol=[(ODE5, "1/8", y0a[:5])])
check("crossing the MUM point: int y0 with the scalar atom of the same equation = closed form", res.values[1],
      hyp5_int(zm)[0] - I0a, TOL + 3)
bad5 = [[y0a[k], y1a[k] * (1 + arb(10) ** (-D + 10) if k == 0 else 1)] for k in range(5)]
res = evaluate([], L5, rows5, ["1/8", "-1/8"], digits=D, mat=[(A5, D5, "1/8", bad5)])
control("MUM point: a planted change of the log solution at 1/8 is caught", res.values[2], vb5, TOL + 3)

# ============================================================================ 7. the cache
print("--- 7. the cache: letters sharing (numerator, denominator) = the same letters spelled apart", flush=True)
shared = []
apart = []
for k in range(12):
    i, j = k % 2, (k // 2) % 2
    shared.append(ker([1, 2], [3, 1], coef=k + 1, mats=[(0, i, j, 1 + k % 3)]))
    apart.append(ker([k + 1, 2 * (k + 1)], [3 * (k + 1), k + 1], coef=k + 1, mats=[(0, i, j, 1 + k % 3)]))
rows7 = [[]] + [[(k, [(k, 1)])] for k in range(12)]
for path in (["1/4", "2/3"], ["1/4", 2]):
    r1 = evaluate([], shared, rows7, path, digits=D, mat=mats("1/4")[:1])
    r2 = evaluate([], apart, rows7, path, digits=D, mat=mats("1/4")[:1])
    check("12 letters, one rational part, path %s: shared = spelled apart" % "->".join(map(str, path)),
          r1.values, r2.values, -D + 2)
apart[5] = ker([6, 12], [18, 6], coef=6 * (1 + arb(10) ** (-D + 8)), mats=[(0, 1, 0, 3)])
r2 = evaluate([], apart, rows7, ["1/4", "2/3"], digits=D, mat=mats("1/4")[:1])
r1 = evaluate([], shared, rows7, ["1/4", "2/3"], digits=D, mat=mats("1/4")[:1])
control("a planted change of one of the 12 letters is caught", r1.values, r2.values, -D + 2)

print("matrix atoms: %d tests, %d failures (digits %d, %.1f s)" % (ntest, nfail, D, time.time() - T0))
sys.exit(1 if nfail else 0)
