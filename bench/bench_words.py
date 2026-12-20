"""Timings of the reference engine on one core: test words of FrobGGPL 0.2 and GPL words
(the latter also with GiNaC)."""
import sys, os, time, subprocess, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests"))
import common
from frobint import G, rat, root, comb
from flint import acb, ctx

p1 = [10, 7, 1]; p2 = [21, 10, 1]; q4 = [0, 36, 49, 14, 1]; s6 = [-36, 0, 49, 0, -14, 0, 1]
words = {
    "W1 (w2, two roots)": ([root(0), root(1)], ["1/2", 2], [p1, p2]),
    "W2 (w4, two roots)": ([root(0), rat(-1), rat(0), root(1)], ["1/2", 2], [p1, p2]),
    "W3 (w2, elliptic)": ([comb(-1, 0), root(0)], [0, "1/2"], [q4]),
    "W4 (w3, elliptic)": ([comb(2, 0), rat(-1), root(0)], [0, "1/2"], [q4]),
    "W5 (w4, genus 2 + quadratic)": ([root(0), rat("3/2"), comb(-2, 1), root(0)], [0, "1/2"], [s6, [35, 12, 1]]),
    "P1 = G(-2,-1,0,-3;1/2)": ([rat(-2), rat(-1), rat(0), rat(-3)], [0, "1/2"], []),
    "P2 = G(-2,-1,0,3/10;7/10)": ([rat(-2), rat(-1), rat(0), rat("3/10")], [0, "7/10"], []),
    "P3 = G(1,0,-1,1/2,0,2;9/10) (w6)": ([rat(1), rat(0), rat(-1), rat("1/2"), rat(0), rat(2)], [0, "9/10"], []),
}
ginac = {
    "P1 = G(-2,-1,0,-3;1/2)": "G({-2,-1,0,-3},1/2)",
    "P2 = G(-2,-1,0,3/10;7/10)": "G({-2,-1,0,3/10},7/10)",
    "P3 = G(1,0,-1,1/2,0,2;9/10) (w6)": "G({1,0,-1,1/2,0,2},9/10)",
}
DS = [int(x) for x in sys.argv[1:]] or [16, 30, 100, 300, 1000, 3000]


def gtime(expr, D):
    with tempfile.NamedTemporaryFile("w", suffix=".ginsh", delete=False) as f:
        f.write("Digits=%d;\ntime(evalf(%s));\n" % (D, expr)); fn = f.name
    try:
        out = subprocess.run(["ginsh", fn], capture_output=True, text=True, stdin=subprocess.DEVNULL,
                             timeout=600).stdout.strip().split("\n")
        return float(out[-1].rstrip("s"))
    except subprocess.TimeoutExpired:
        return float("inf")
    finally:
        os.unlink(fn)


print("%-36s" % "word" + "".join("%12s" % ("D=%d" % D) for D in DS))
for name, (word, path, rads) in words.items():
    row = []
    for D in DS:
        reps = 3 if D <= 300 else 1
        best = 1e9
        for _ in range(reps):
            t = time.process_time()
            v, r = G(word, path, radicands=rads, digits=D)
            best = min(best, time.process_time() - t)
        assert r.log10_error < -D, (name, D, r.log10_error)
        row.append(best)
    print("%-36s" % name + "".join("%10.2f ms" % (1e3 * x) for x in row))
    if name in ginac:
        row = [gtime(ginac[name], D) if D <= 1000 else float("nan") for D in DS]
        print("%-36s" % "   GiNaC" + "".join("%10.2f ms" % (1e3 * x) for x in row))
