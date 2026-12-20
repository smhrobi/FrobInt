"""Holonomic kernels: functions defined by a linear differential equation (periods, hypergeometric
functions, Bessel functions) inside iterated integrals."""
import common, sys, time
from fractions import Fraction
from frobint import G, rat, root, comb, ker, num, evaluate, to_acb, word_rows
from flint import acb, arb, ctx

D = int(sys.argv[1]) if len(sys.argv) > 1 else 40
ctx.prec = int(3.33 * D) + 300
nfail = 0; ntest = 0


def check(name, val, ref, tol=None):
    global nfail, ntest
    ntest += 1
    d = common.log10abs(val - ref) - max(0.0, common.log10abs(ref))
    ok = d < (tol if tol else -D + 3)
    if not ok:
        nfail += 1
    print("%-4s %-72s diff 1e%.0f" % ("ok" if ok else "FAIL", name, d))


pi = acb.pi()
Q = lambda s: to_acb(Fraction(s))


def K(m):
    return m.elliptic_k()


def E(m):
    return m.elliptic_e()


def Kp(m):
    return (E(m) - (1 - m) * K(m)) / (2 * m * (1 - m))


# ---- 1. K(t):  t(1-t) K'' + (1-2t) K' - K/4 = 0
odeK = [["-1/4"], [1, -2], [0, 1, -1]]


def atomK(pt):
    m = Q(pt)
    return (odeK, pt, [K(m), Kp(m)])


F = lambda m: 2 * (E(m) - (1 - m) * K(m))        # primitive of K
kK = ker([1], [1], hols=[(0, 0, 1)])
v, r = G([kK], ["1/4", "1/2"], digits=D, hol=[atomK("1/4")])
check("Int K(t) dt, 1/4 -> 1/2 (regular points)", v, F(Q("1/2")) - F(Q("1/4")))
v, r = G([kK], [0, "1/2"], digits=D, hol=[atomK("1/8")])
check("Int K, base at t = 0 (singular point of the equation)", v, F(Q("1/2")))
v, r = G([kK], [0, 1], digits=D, hol=[atomK("1/8")])
check("Int_0^1 K = 2 (ends at t = 1 where K has a logarithm)", v, acb(2))
v, r = G([kK], ["1/4", "9/10"], digits=D, hol=[atomK("1/4")])
check("Int K up to 9/10 (step in the chart at t = 1)", v, F(Q("9/10")) - F(Q("1/4")))
v, r = G([kK], ["1/4", (0, 1), "-5"], digits=D, hol=[atomK("1/4")])
check("Int K along a complex path to t = -5", v, F(acb(-5)) - F(Q("1/4")))
# kernel with K^(-2):  Int dt/(t(1-t)K^2) = -(4/pi) [K(1-t)/K(t)]
kT = ker([1], [0, 1, -1], hols=[(0, 0, -2)])
tau = lambda m: K(1 - m) / K(m)
v, r = G([kT], ["1/4", "2/3"], digits=D, hol=[atomK("1/4")])
check("Int dt/(t(1-t)K^2) = -(4/pi) [K(1-t)/K(t)]  (inverse powers)", v, -(4 / pi) * (tau(Q("2/3")) - tau(Q("1/4"))))
# derivative as a kernel
kKp = ker([1], [1], hols=[(0, 1, 1)])
v, r = G([kKp], ["1/4", "2/3"], digits=D, hol=[atomK("1/4")])
check("Int K'(t) dt = K(2/3) - K(1/4)  (derivative of the atom)", v, K(Q("2/3")) - K(Q("1/4")))
# weight 3 words with K, a square root and a rational letter: shuffle and composition
rads = [[0, 4, 1]]
a1 = kK; a2 = root(0); a3 = rat(-1); a4 = ker([1], [2, 1], [0], hols=[(0, 0, 1)])


def g(word, path, pt, **kw):
    return G(word, path, radicands=rads, digits=D, hol=[atomK(pt)], **kw)[0]


for path, pt in ((["1/4", "3/4"], "1/4"), ([0, "1/2"], "1/8"), ([0, 1], "1/8")):
    check("shuffle K x sqrt %s" % (path,), g([a1], path, pt) * g([a2], path, pt),
          g([a1, a2], path, pt) + g([a2, a1], path, pt))
    check("shuffle (K sqrt/(t+2), -1) x K %s" % (path,), g([a4, a3], path, pt) * g([a1], path, pt),
          g([a1, a4, a3], path, pt) + g([a4, a1, a3], path, pt) + g([a4, a3, a1], path, pt))
w = [a1, a4, a3, a2]
lhs = g(w, ["1/4", "9/10"], "1/4")
rhs = acb(0)
for k in range(len(w) + 1):
    left = g(w[:k], ["1/2", "9/10"], "1/2") if k > 0 else acb(1)
    right = g(w[k:], ["1/4", "1/2"], "1/4") if k < len(w) else acb(1)
    rhs += left * right
check("path composition, weight 4 with K", lhs, rhs)
check("step size 0.12", g(w, ["1/4", "9/10"], "1/4", theta=0.12), lhs)
# weight 2 against numerical integration
lo, hi = Q("1/4"), Q("3/4")
ref = acb.integral(lambda t, a: K(t) * ((1 + t).log() - (1 + lo).log()), lo, hi, rel_tol=2.0 ** (-90))
v, r = G([kK, rat(-1)], ["1/4", "3/4"], digits=30, hol=[atomK("1/4")])
check("G(K, -1; 1/4 -> 3/4) vs numerical integration", v, ref, tol=-24)

# ---- 2. 2F1(a,b;c;t): t(1-t) y'' + (c - (a+b+1)t) y' - ab y = 0   (non-integer exponents 1-c, c-a-b)
a_, b_, c_ = Fraction(1, 3), Fraction(3, 4), Fraction(5, 2)
odeF = [[str(-a_ * b_)], [str(c_), str(-(a_ + b_ + 1))], [0, 1, -1]]
f = lambda z, da=0: z.hypgeom_2f1(to_acb(a_ + da), to_acb(b_ + da), to_acb(c_ + da))
fp = lambda z: to_acb(a_ * b_ / c_) * f(z, 1)


def atomF(pt):
    z = Q(pt)
    return (odeF, pt, [f(z), fp(z)])


prim = lambda z: to_acb((c_ - 1) / ((a_ - 1) * (b_ - 1))) * (z.hypgeom_2f1(to_acb(a_ - 1), to_acb(b_ - 1), to_acb(c_ - 1)) - 1)
kF = ker([1], [1], hols=[(0, 0, 1)])
v, r = G([kF], [0, "1/2"], digits=D, hol=[atomF("1/8")])
check("Int_0^(1/2) 2F1(1/3,3/4;5/2;t) dt (base at 0, exponents 0 and -3/2)", v, prim(Q("1/2")))
v, r = G([kF], ["1/4", "9/10"], digits=D, hol=[atomF("1/4")])
check("the same, 1/4 -> 9/10 through the chart at 1 (exponent 17/12)", v, prim(Q("9/10")) - prim(Q("1/4")))
v, r = G([kF], ["1/4", "40"], digits=D, hol=[atomF("1/4")], bow="below")
check("the same, 1/4 -> 40 across t = 1 and in the chart at infinity", v, prim(acb(40)) - prim(Q("1/4")))

# ---- 3. a Calabi-Yau operator (quintic): theta^4 - 5 t (5 theta+1)(5 theta+2)(5 theta+3)(5 theta+4)
#        in d/dt form:  sum_i P_i(t) y^(i);  maximal unipotent monodromy at t = 0
# theta^4 = t^4 D^4 + 6 t^3 D^3 + 7 t^2 D^2 + t D
# (5th+1)(5th+2)(5th+3)(5th+4) = 625 th^4 + 1250 th^3 + 875 th^2 + 250 th + 24
#   th^3 = t^3 D^3 + 3 t^2 D^2 + t D ;  th^2 = t^2 D^2 + t D
lhs_ = {4: [0, 0, 0, 0, 1], 3: [0, 0, 0, 6], 2: [0, 0, 7], 1: [0, 1], 0: [0]}
c4 = {4: 625, 3: 625 * 6 + 1250, 2: 625 * 7 + 1250 * 3 + 875, 1: 625 + 1250 + 875 + 250, 0: 24}
odeQ = []
for i in range(5):
    lst = list(lhs_[i]) + [0] * 6
    lst[i + 1] -= 5 * c4[i]
    while len(lst) > 1 and lst[-1] == 0:
        lst.pop()
    odeQ.append(lst)
import math
tq = Q("1/50000")
def psi0_ders(t, nd):
    out = []
    for d in range(nd):
        s = acb(0)
        for n in range(d, 400):
            term = acb(math.factorial(5 * n) // math.factorial(n) ** 5) * math.perm(n, d) * t ** (n - d)
            s += term
            if n > d + 3 and common.log10abs(term) < -D - 40:
                break
        out.append(s)
    return out
kQ = ker([1], [1], hols=[(0, 0, 1)])
v, r = G([kQ], [0, "1/10000"], digits=D, hol=[(odeQ, "1/50000", psi0_ders(tq, 4))])
x = Q("1/10000"); s = acb(0)
for n in range(0, 400):
    term = acb(math.factorial(5 * n) // math.factorial(n) ** 5) * x ** (n + 1) / (n + 1)
    s += term
    if n > 3 and common.log10abs(term) < -D - 40:
        break
check("quintic period (order 4, exponents 0,0,0,0): Int_0^x psi_0", v, s)
from frobint import Problem, HolAtom, Chart, frobenius_basis
P = Problem([], [kQ], word_rows([0]), ctx.prec, hol=[HolAtom(odeQ, "1/50000", psi0_ders(tq, 4))])
ch = Chart(8)
bas = frobenius_basis(P.hol[0], P, 0, ch)
keys = sorted(bas[1].keys(), key=lambda kk: kk[1])
check("its logarithmic solution: psi_1 = psi_0 log t + 770 t + ...", bas[1][keys[0]][1][1], acb(770))
check("   and the coefficient 120 t of psi_0", bas[0][keys[0]][1][1], acb(120))

# ---- 4. Bessel J_0: t^2 y'' + t y' + t^2 y = 0 (irregular at infinity: only finite paths)
odeJ = [[0, 0, 1], [0, 1], [0, 0, 1]]
J = lambda z, n=0: z.bessel_j(acb(n))
v, r = G([ker([1], [1], hols=[(0, 0, 1)])], [0, 12], digits=D, hol=[(odeJ, "1/4", [J(Q("1/4")), -J(Q("1/4"), 1)])])
x = acb(12); s = acb(0)
for n in range(0, 400):
    term = (-1) ** n * (x / 2) ** (2 * n) * x / (acb(math.factorial(n)) ** 2 * (2 * n + 1))
    s += term
    if n > 12 and common.log10abs(term) < -D - 30:
        break
check("Int_0^12 J_0(t) dt (transcendental kernel)", v, s)

# ---- 5. timings
t0 = time.perf_counter(); v, r = G(w, ["1/4", "9/10"], radicands=rads, digits=30, hol=[atomK("1/4")]); t1 = time.perf_counter()
print("time, weight 4 with K(t), a square root and a pole, 30 digits: %.1f ms, %d charts" % (1e3 * (t1 - t0), len(r.steps)))
t0 = time.perf_counter(); v, r = G(w, [0, 1], radicands=rads, digits=30, hol=[atomK("1/8")]); t1 = time.perf_counter()
print("time, the same from 0 to 1: %.1f ms, %d charts" % (1e3 * (t1 - t0), len(r.steps)))
print("\n%d tests, %d failures (digits %d)" % (ntest, nfail, D))
sys.exit(1 if nfail else 0)
