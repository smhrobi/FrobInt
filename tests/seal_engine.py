"""Seal test of the engine: random words of weight 1 to 8 over all kinds of kernels, on paths with
all kinds of special points, checked by identities that hold exactly:
   shuffle product, composition of paths, reversal of the path, deformation of the path,
   crossing below/above against a detour, two directions to infinity,
   independence of the number of digits and of the step size.
usage: seal_engine.py [digits] [cases per configuration] [seed]"""
import sys, random, itertools
import common
from fractions import Fraction
from frobint import rat, root, comb, ker, evaluate, trie_rows, G
from flint import acb, arb, ctx

D = int(sys.argv[1]) if len(sys.argv) > 1 else 40
NC = int(sys.argv[2]) if len(sys.argv) > 2 else 25
random.seed(int(sys.argv[3]) if len(sys.argv) > 3 else 20261214)
ctx.prec = int(3.33 * D) + 200
TOL = -D + 4
nfail = ntest = 0
worst = -1e9

RADS = [[10, 7, 1],                    # 0  (t+2)(t+5)
        [0, 4, 1],                     # 1  t(t+4)                 branch point 0
        [0, 36, 49, 14, 1],            # 2  t(t+1)(t+4)(t+9)       elliptic, branch point 0
        [6, 11, 6, 1],                 # 3  (t+1)(t+2)(t+3)        elliptic
        [36, 0, 49, 0, 14, 0, 1],      # 4  (t^2+1)(t^2+4)(t^2+9)  genus two
        [3, -2, -1],                   # 5  (1-t)(t+3)             branch point 1
        [1, -1],                       # 6  1-t
        [0, 1],                        # 7  t
        [2, 1]]                        # 8  t+2
# the equation of K(t): t(1-t) K'' + (1-2t) K' - K/4 = 0
ODEK = [["-1/4"], [1, -2], [0, 1, -1]]


def atomK(pt):
    """K and K' at the point pt ("p/q" or "re,im"); for a singular base point the point must lie
    on the first leg of the path"""
    fr = lambda x: arb(Fraction(x).numerator) / Fraction(x).denominator
    m = acb(fr(pt.split(",")[0]), fr(pt.split(",")[1])) if "," in pt else acb(fr(pt))
    K, E = m.elliptic_k(), m.elliptic_e()
    return (ODEK, pt, [K, (E - (1 - m) * K) / (2 * m * (1 - m))])


L = {   # name -> letter
    "0": rat(0), "1": rat(1), "-1": rat(-1), "2": rat(2), "-1/3": rat("-1/3"), "1/2": rat("1/2"),
    "c": rat("3/2,1/2"), "-3": rat(-3),
    "r0": root(0), "r1": root(1), "r2": root(2), "r3": root(3), "r4": root(4), "r5": root(5),
    "c0": comb(-1, 0), "c2": comb("-1/3", 2), "c3": comb(2, 3), "c4": comb("1/2", 4), "c2b": comb(-2, 2),
    "n2": ker([0, 1], [1], [2]), "n3": ker([0, 0, 1], [3, 1], [3]), "n4": ker([0, 1], [1], [4]),
    "n4b": ker([1, 0, 1], [1], [4]),
    "mix": ker([1], [3, 1], [0, 3]),                                   # two different roots
    "p1": ker([1], [1], pows=[(7, "-2/3"), (6, "1/5")]),               # t^(-2/3) (1-t)^(1/5)
    "p2": ker([1], [3, 1], pows=[(8, "1/3")]),                         # (t+2)^(1/3)/(t+3)
    "p3": ker([1], [1], pows=[(8, "1/5,1/3")]),                        # complex power
    "K": ker([1], [1], hols=[(0, 0, 1)]),                              # K(t)
    "K2": ker([1], [0, 1, -1], hols=[(0, 0, -2)]),                     # 1/(t(1-t)K^2)
    "dbl": ker([1], [4, 4, 1]),                                        # 1/(t+2)^2
}
NAMES = list(L)
LET = [L[k] for k in NAMES]
IDX = {k: i for i, k in enumerate(NAMES)}


def ev(words, path, hol=(), digits=None, **kw):
    """values of a list of words (tuples of names)"""
    rows, idx = trie_rows([tuple(IDX[a] for a in w) for w in words])
    res = evaluate(RADS, LET, rows, path, digits=digits or D, hol=list(hol), **kw)
    return [res.values[i] for i in idx]


def check(name, a, b, tol=None):
    global nfail, ntest, worst
    ntest += 1
    d = common.log10abs(a - b) - max(0.0, common.log10abs(a), common.log10abs(b))
    worst = max(worst, d - (tol or TOL))
    if d > (tol or TOL):
        nfail += 1
        print("FAIL %s   1e%.0f   %s   %s" % (name, d, a.str(20, radius=False), b.str(20, radius=False)), flush=True)


def shuffles(u, v):
    if not u:
        return [tuple(v)]
    if not v:
        return [tuple(u)]
    return [(u[0],) + s for s in shuffles(u[1:], v)] + [(v[0],) + s for s in shuffles(u, v[1:])]


def rword(pool, wmin, wmax):
    return tuple(random.choice(pool) for _ in range(random.randint(wmin, wmax)))


def guard(f):
    """an exception of the engine is a failure of the check, with the case in the message"""
    def g(tag, *a, **k):
        global nfail, ntest
        st = random.getstate()
        try:
            return f(tag, *a, **k)
        except Exception as e:
            random.setstate(st)
            w = rword(a[0], 1, 1)
            ntest += 1; nfail += 1
            print("FAIL %s: %s: %s" % (tag, type(e).__name__, str(e)[:150]), flush=True)
    return g


@guard
def t_shuffle(tag, pool, path, hol=(), wmax=4, **kw):
    u, v = rword(pool, 1, wmax), rword(pool, 1, wmax)
    sh = shuffles(u, v)
    vals = ev([u, v] + sh, path, hol, **kw)
    tot = acb(0)
    for x in vals[2:]:
        tot = tot + x
    check("%s shuffle %s x %s" % (tag, u, v), vals[0] * vals[1], tot)


@guard
def t_compose(tag, pool, a, b, c, hol_a=(), hol_b=(), wmax=6, **kw):
    w = rword(pool, 1, wmax)
    n = len(w)
    whole = ev([w], [a, b, c], hol_a, **kw)[0]
    left = ev([w[:k] for k in range(1, n + 1)], [b, c], hol_b, **kw)       # I(w_1..w_k; b -> c)
    right = ev([w[k:] for k in range(0, n)], [a, b], hol_a, **kw)          # I(w_{k+1}..w_n; a -> b)
    tot = right[0]
    for k in range(1, n + 1):
        tot = tot + left[k - 1] * (right[k] if k < n else acb(1))
    check("%s composition %s" % (tag, w), whole, tot)


@guard
def t_two(tag, pool, path1, path2, hol=(), wmax=8, kw1=None, kw2=None, hol2=None):
    w = rword(pool, 1, wmax)
    a = ev([w], path1, hol, **(kw1 or {}))[0]
    b = ev([w], path2, hol if hol2 is None else hol2, **(kw2 or {}))[0]
    check("%s %s" % (tag, w), a, b)


ALG = ["-1", "2", "-1/3", "c", "-3", "r0", "r3", "r4", "c0", "c3", "n3", "n4", "n4b", "mix", "p2", "p3", "dbl"]
AT0 = ["0", "r1", "r2", "c2", "c2b", "n2", "p1"]            # singular at t = 0
AT1 = ["1", "r5"]                                           # singular at t = 1 (integrable or logarithmic)
ATH = ["1/2", "c4"]                                         # pole at t = 1/2

for case in range(NC):
    # --- regular points
    t_shuffle("regular", ALG + AT0 + AT1 + ATH, ["1/5", "2/5"])
    t_compose("regular", ALG + AT0 + AT1 + ATH, "1/5", "3/10", "2/5")
    t_two("regular: straight = corner", ALG + AT0 + AT1 + ATH, ["1/5", "2/5"], ["1/5", ("3/10", "1/5"), "2/5"])
    t_two("regular: complex end point, two paths", ALG + AT0 + AT1 + ATH, ["1/5", ("3/10", "1/4")],
          ["1/5", ("1/5", "1/5"), ("3/10", "1/4")])
    w = rword(ALG + AT0 + AT1 + ATH, 1, 8)
    a = ev([w], ["1/5", "2/5"])[0]
    b = ev([w[::-1]], ["2/5", "1/5"])[0]
    check("regular: reversal %s" % (w,), a, b * (-1) ** len(w))
    check("regular: 2.5 times the digits %s" % (w,), a, ev([w], ["1/5", "2/5"], digits=int(2.5 * D))[0])
    check("regular: step ratio 1/7 %s" % (w,), a, ev([w], ["1/5", "2/5"], theta=1.0 / 7)[0])
    # --- base point at a pole and branch point
    t_shuffle("base 0", ALG + AT0 + AT1, [0, "2/5"])
    t_compose("base 0", ALG + AT0 + AT1, 0, "1/5", "2/5")
    t_two("base 0: straight = corner", ALG + AT0 + AT1, [0, "2/5"], [0, ("1/5", "1/10"), "2/5"])
    w = rword(ALG + AT0 + AT1, 1, 8)
    check("base 0: 2.5 times the digits %s" % (w,), ev([w], [0, "2/5"])[0], ev([w], [0, "2/5"], digits=int(2.5 * D))[0])
    # --- end point at a pole and branch point, a pole on the way
    t_shuffle("end 1", ALG + AT1 + ATH, ["1/5", 1])
    t_compose("end 1", ALG + AT1 + ATH, "1/5", "3/4", 1)
    t_shuffle("from 0 to 1", ALG + AT0 + AT1, [0, 1], wmax=3)
    t_compose("from 0 to 1", ALG + AT0 + AT1, 0, "2/5", 1)
    # --- crossing a pole and a branch point
    t_two("crossing 1/2 below = detour below", ALG + AT0 + ATH, ["1/5", "3/4"], ["1/5", ("1/2", "-1/4"), "3/4"])
    t_two("crossing 1/2 above = detour above", ALG + AT0 + ATH, ["1/5", "3/4"], ["1/5", ("1/2", "1/4"), "3/4"],
          kw1=dict(bow="above"))
    t_two("crossing 1/2 and 1 below = detour below", ALG + AT0 + AT1 + ATH, ["1/5", "7/4"], ["1/5", (1, "-1/2"), "7/4"], wmax=6)
    t_two("crossing 1/2 and 1 above = detour above", ALG + AT0 + AT1 + ATH, ["1/5", "7/4"], ["1/5", (1, "1/2"), "7/4"],
          wmax=6, kw1=dict(bow="above"))
    t_shuffle("crossing", ALG + AT0 + AT1 + ATH, ["1/5", "7/4"])
    # --- infinity
    INF = ["-1", "-3", "r0", "r3", "r4", "c0", "n3", "n4", "mix", "p2", "dbl", "-1/3"]
    t_two("infinity: two directions", INF, ["1/5", "inf"], ["1/5", "inf:1,1/4"], wmax=6)
    # the shuffle product holds for regularised values only if the divergences are logarithmic:
    # without the letters that grow like a power at infinity (n3 ~ t^(-1/2), p2 ~ t^(-2/3))
    t_shuffle("infinity", [a for a in INF if a not in ("n3", "p2")], ["1/5", "inf"], wmax=3)
    t_compose("infinity", INF, "1/5", 3, "inf")
    # --- a period as kernel
    HOLP = ALG + ["K", "K2", "K"]
    t_shuffle("K(t)", HOLP, ["1/5", "2/5"], [atomK("1/5")], wmax=3)
    t_compose("K(t)", HOLP, "1/5", "3/10", "2/5", [atomK("1/5")], [atomK("3/10")], wmax=5)
    t_two("K(t): straight = corner", HOLP, ["1/5", "2/5"], ["1/5", ("3/10", "1/5"), "2/5"], [atomK("1/5")], wmax=5)
    t_two("K(t): base 0, straight = corner", HOLP + AT0, [0, "2/5"], [0, ("1/5", "1/10"), "2/5"], [atomK("1/8")], wmax=4,
          hol2=[atomK("1/10,1/20")])

# --- matrix atoms (release 2.4): the K system as a 2x2 matrix atom Y = ((K(t), K(1-t)), (K'(t), -K'(1-t))); random
#     words with its entries against the same words with two scalar atoms (K(t), K(1-t)), and identities
SYSK = [[[], [0, 1, -1]], [["1/4"], [-1, 2]]]


def _pt(pt):
    fr = lambda x: arb(Fraction(x).numerator) / Fraction(x).denominator
    return acb(fr(pt.split(",")[0]), fr(pt.split(",")[1])) if "," in pt else acb(fr(pt))


def matK(pt):
    m = _pt(pt)
    kp = lambda z: (z.elliptic_e() - (1 - z) * z.elliptic_k()) / (2 * z * (1 - z))
    return (SYSK, [0, 1, -1], pt, [[m.elliptic_k(), (1 - m).elliptic_k()], [kp(m), -kp(1 - m)]])


def atomKc(pt):
    m = 1 - _pt(pt)
    K, E = m.elliptic_k(), m.elliptic_e()
    return (ODEK, pt, [K, -(E - (1 - m) * K) / (2 * m * (1 - m))])


XM = {"MK": ker([1], [1], mats=[(0, 0, 0, 1)]), "MKc": ker([1], [1], mats=[(0, 0, 1, 1)]),
      "MKp": ker([0, 1], [1], mats=[(0, 1, 0, 1)]), "MK2": ker([1], [0, 1, -1], mats=[(0, 0, 0, -2)]),
      "MKK": ker([1], [2, 1], mats=[(0, 0, 0, 1), (0, 0, 1, 1)])}
XH = {"MK": ker([1], [1], hols=[(0, 0, 1)]), "MKc": ker([1], [1], hols=[(1, 0, 1)]),
      "MKp": ker([0, 1], [1], hols=[(0, 1, 1)]), "MK2": ker([1], [0, 1, -1], hols=[(0, 0, -2)]),
      "MKK": ker([1], [2, 1], hols=[(0, 0, 1), (1, 0, 1)])}
XNAMES = NAMES + list(XM)
XIDX = {k: i for i, k in enumerate(XNAMES)}


def evm(words, path, kind, pt, **kw):
    rows, idx = trie_rows([tuple(XIDX[a] for a in w) for w in words])
    lets = LET + [XM[k] if kind == "M" else XH[k] for k in XM]
    if kind == "M":
        res = evaluate(RADS, lets, rows, path, digits=D, mat=[matK(pt)], **kw)
    else:
        res = evaluate(RADS, lets, rows, path, digits=D, hol=[atomK(pt), atomKc(pt)], **kw)
    return [res.values[i] for i in idx]


@guard
def t_mat(tag, pool, path, pt, wmax=6, nw=3, **kw):
    ws = [rword(pool, 1, wmax) for _ in range(nw)]
    a = evm(ws, path, "M", pt, **kw)
    b = evm(ws, path, "H", pt, **kw)
    for w, x, y in zip(ws, a, b):
        check("%s: matrix = scalar atoms %s" % (tag, w), x, y)


@guard
def t_mat_shuffle(tag, pool, path, pt, wmax=3, **kw):
    u, v = rword(pool, 1, wmax), rword(pool, 1, wmax)
    sh = shuffles(u, v)
    vals = evm([u, v] + sh, path, "M", pt, **kw)
    tot = acb(0)
    for x in vals[2:]:
        tot = tot + x
    check("%s shuffle %s x %s" % (tag, u, v), vals[0] * vals[1], tot)


@guard
def t_mat_two(tag, pool, path1, path2, pt, wmax=6, kw1=None, kw2=None):
    w = rword(pool, 1, wmax)
    check("%s %s" % (tag, w), evm([w], path1, "M", pt, **(kw1 or {}))[0], evm([w], path2, "M", pt, **(kw2 or {}))[0])


MX = list(XM)
MX1 = [k for k in MX if k != "MK2"]               # 1/K^2: no chart at t = 1 (K has a logarithm there)
for case in range(NC):
    t_mat("matrix atom, regular", ALG + AT0 + AT1 + ATH + MX + MX, ["1/5", "2/5"], "1/5")
    t_mat("matrix atom, base 0", ALG + AT0 + AT1 + MX + MX, [0, "2/5"], "1/8", wmax=4)
    t_mat("matrix atom, end 1", ALG + AT1 + ATH + MX1 + MX1, ["1/5", 1], "1/5", wmax=4)
    t_mat("matrix atom, crossing 1/2 and 1 below", ALG + AT0 + AT1 + ATH + MX1 + MX1, ["1/5", "7/4"], "1/5", wmax=4)
    t_mat("matrix atom, crossing 1/2 and 1 above", ALG + AT0 + AT1 + ATH + MX1 + MX1, ["1/5", "7/4"], "1/5", wmax=4,
          bow="above")
    t_mat_shuffle("matrix atom, regular", ALG + AT0 + AT1 + ATH + MX + MX, ["1/5", "2/5"], "1/5")
    t_mat_two("matrix atom: straight = corner", ALG + AT0 + AT1 + ATH + MX + MX, ["1/5", "2/5"],
              ["1/5", ("3/10", "1/5"), "2/5"], "1/5")
    t_mat_two("matrix atom: crossing 1 below = detour below", ALG + AT0 + AT1 + MX1 + MX1, ["1/5", "7/4"],
              ["1/5", (1, "-1/2"), "7/4"], "1/5", wmax=4)

# --- atoms normalised at a singular base point (release 2.5): the system of (K, theta K) at t = 0 (nilpotent residue),
#     Y = H(t) t^R0 C (local=True), against the same words with the atom given at 1/8 by the closed form of H t^R0 C:
#     columns y0 = (2/pi) K(t), y1 = (8 log 2/pi) K(t) - 2 K(1-t) and their theta derivatives
SYSTK = [[[], [1, -1]], [[0, "1/4"], [0, 1]]]


def ynf(pt, C):
    m = _pt(pt)
    kp = lambda z: (z.elliptic_e() - (1 - z) * z.elliptic_k()) / (2 * z * (1 - z))
    l2 = arb(2).log()
    Y = [[2 / arb.pi() * m.elliptic_k(), 8 * l2 / arb.pi() * m.elliptic_k() - 2 * (1 - m).elliptic_k()],
         [2 / arb.pi() * m * kp(m), m * (8 * l2 / arb.pi() * kp(m) + 2 * kp(1 - m))]]
    Cq = [[acb(arb(Fraction(x).numerator) / Fraction(x).denominator) for x in row] for row in C]
    return [[Y[i][0] * Cq[0][j] + Y[i][1] * Cq[1][j] for j in range(2)] for i in range(2)]


XL = {"LK0": ker([1], [1], mats=[(0, 0, 0, 1)]), "LK1": ker([1], [1], mats=[(0, 0, 1, 1)]),
      "LKt": ker([1], [1, 1], mats=[(0, 1, 1, 1), (0, 0, 0, 1)]), "LKi": ker([1], [1, 1], mats=[(0, 0, 0, -1)])}
LNAMES = NAMES + list(XL)
LIDX = {k: i for i, k in enumerate(LNAMES)}


def evl(words, path, mat, **kw):
    rows, idx = trie_rows([tuple(LIDX[a] for a in w) for w in words])
    res = evaluate(RADS, LET + [XL[k] for k in XL], rows, path, digits=D, mat=mat, **kw)
    return [res.values[i] for i in idx]


@guard
def t_local(tag, pool, path, C, wmax=5, nw=3, **kw):
    ws = [rword(pool, 1, wmax) for _ in range(nw)]
    a = evl(ws, path, [(SYSTK, [0, 1, -1], path[0], C, False, True)], **kw)
    b = evl(ws, path, [(SYSTK, [0, 1, -1], "1/8", ynf("1/8", C))], **kw)
    for w, x, y in zip(ws, a, b):
        check("%s: local atom at 0 = atom given at 1/8 %s" % (tag, w), x, y)


LX = list(XL)
for case in range(NC):
    C = [[random.choice(["1", "2", "-1/3", "0"]), random.choice(["1", "1/5", "0"])],
         [random.choice(["0", "1", "-2"]), random.choice(["1", "3/7"])]]
    C = [[Fraction(x) for x in row] for row in C]
    if C[0][0] * C[1][1] - C[0][1] * C[1][0] == 0:
        C[1][1] += 1
    LP = LX if C[1][0] == 0 else LX[:3]           # 1/Y[0][0]: only without a logarithm at 0
    t_local("local atom, base 0", ALG + AT0 + AT1 + LP + LP, [0, "2/5"], C)
    t_local("local atom, base 0, crossing 1/2 and 1", ALG + AT0 + AT1 + ATH + LX[:3] + LX[:3], [0, "7/4"], C, wmax=4)

# --- special points against GiNaC: words in 0, 1, -1 at x = 1 (constants), weight up to 6
import subprocess, shutil, tempfile, os
if shutil.which("ginsh"):
    cases = []
    while len(cases) < 2 * NC:
        w = [random.choice(["0", "1", "-1"]) for _ in range(random.randint(1, 6))]
        if w[0] != "1" and w[-1] != "0":             # convergent at both ends
            cases.append(w)
    with tempfile.NamedTemporaryFile("w", suffix=".ginsh", delete=False) as f:
        f.write("Digits=%d;\n" % (D + 10) + "".join("evalf(G({%s},1));\n" % ",".join(w) for w in cases)); fn = f.name
    out = subprocess.run(["ginsh", fn], capture_output=True, text=True, stdin=subprocess.DEVNULL).stdout.strip().split("\n")[1:]
    os.unlink(fn)
    for w, ref in zip(cases, out):
        v = G([rat(int(a)) for a in w], [0, 1], digits=D)[0]
        check("GiNaC, x = 1: G(%s; 1)" % ",".join(w), v, common.parse_ginac(ref))

print("seal test of the engine: %d checks, %d failures (digits %d, %d cases per configuration)" % (ntest, nfail, D, NC))
sys.exit(1 if nfail else 0)
