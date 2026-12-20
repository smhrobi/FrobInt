"""The point at infinity: end points at infinity and large arguments."""
import common, sys, time
from frobint import G, rat, root, comb, ker, num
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
    print("%-4s %-66s diff 1e%.0f" % ("ok" if ok else "FAIL", name, d))


pi = acb.pi()
v, r = G([comb(-1, 0)], [0, "inf"], radicands=[[0, 1]], digits=D)
check("Int_0^inf dt/((t+1) sqrt t) = pi", v, pi)
v, r = G([root(0)], [0, "inf"], radicands=[[6, 11, 6, 1]], digits=D)
check("Int_0^inf dt/sqrt((t+1)(t+2)(t+3)) = 2 R_F(1,2,3)", v, 2 * acb.elliptic_rf(acb(1), acb(2), acb(3)))
v, r = G([root(0)], ["1/2", "inf"], radicands=[[6, 11, 6, 1]], digits=D)
check("the same from 1/2: 2 R_F(3/2,5/2,7/2)", v, 2 * acb.elliptic_rf(acb(1.5), acb(2.5), acb(3.5)))
# even degree: split at 1 and invert the outer part
p = [24, 50, 35, 10, 1]            # (t+1)(t+2)(t+3)(t+4)
pinv = [1, 10, 35, 50, 24]         # tau^4 p(1/tau)
v, r = G([root(0)], [0, "inf"], radicands=[p], digits=D)
a1, _ = G([root(0)], [0, 1], radicands=[p], digits=D)
a2, _ = G([root(0)], [0, 1], radicands=[pinv], digits=D)
check("quartic radicand, 0 -> inf, against the inverted integral", v, a1 + a2)
v, r = G([root(0)], [0, "inf:-1"], radicands=[[24, -50, 35, -10, 1]], digits=D)
check("towards -infinity (mirror image)", v, -(a1 + a2))
# regularisation at infinity and shuffle there
x0 = ["1/3", "inf"]
A = rat(0); B = comb(-1, 0); C = root(1); rads = [[0, 1], [6, 11, 6, 1]]
g = lambda w: G(w, x0, radicands=rads, digits=D)[0]
check("G(0; 1/3 -> inf) regularised = -log(1/3)", g([A]), -acb(1) / 3 * 0 - (acb(1) / 3).log())
check("shuffle at infinity, w1 x w1", g([A]) * g([C]), g([A, C]) + g([C, A]))
check("shuffle at infinity, w2 x w1", g([B, C]) * g([A]), g([A, B, C]) + g([B, A, C]) + g([B, C, A]))
# composition through infinity versus a large finite point
w = [B, C, rat(-2)]
big = "1000000"
lhs = G(w, ["1/3", big], radicands=rads, digits=D)
t = time.perf_counter(); lhs = G(w, ["1/3", big], radicands=rads, digits=D); dt = time.perf_counter() - t
ref = G(w, ["1/3", big], radicands=rads, digits=D + 10, theta=0.13)
check("large end point 10^6 (steps %d, %.1f ms), two step sizes" % (len(lhs[1].steps), 1e3 * dt), lhs[0], ref[0])
v1 = G(w, ["1/3", ("0", "5"), "-1000000"], radicands=rads, digits=D)
v2 = G(w, ["1/3", ("0", "5"), "-1000000"], radicands=rads, digits=D + 10, theta=0.13)
check("path over the top to -10^6 (steps %d)" % len(v1[1].steps), v1[0], v2[0])
# GiNaC value at a large argument
import subprocess, tempfile, os
with tempfile.NamedTemporaryFile("w", suffix=".ginsh", delete=False) as f:
    f.write("Digits=%d;\nevalf(G({-1,0,-2,-1/2},1000000));\n" % (D + 10)); fn = f.name
out = subprocess.run(["ginsh", fn], capture_output=True, text=True, stdin=subprocess.DEVNULL).stdout.strip().split("\n")
os.unlink(fn)
v, r = G([rat(-1), rat(0), rat(-2), rat("-1/2")], [0, "1000000"], digits=D)
check("GiNaC G(-1,0,-2,-1/2; 10^6) (steps %d)" % len(r.steps), v, common.parse_ginac(out[-1]))
print("\n%d tests, %d failures (digits %d)" % (ntest, nfail, D))
sys.exit(1 if nfail else 0)
