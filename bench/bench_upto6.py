"""GPLs of weight 1 to 6 at 30 digits: FrobInt (engine) and GiNaC (libginac called from C++,
bench/ginac_direct.cpp, compiled with  g++ -O2 ginac_direct.cpp -lginac -lcln -o ginac_direct).
CPU time, one core.  usage: bench_upto6.py [digits] [path of the compiled driver]"""
import sys, os, time, subprocess
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests"))
import common
from frobint import G, rat
from flint import acb, arb, ctx

D = int(sys.argv[1]) if len(sys.argv) > 1 else 30
DRIVER = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "ginac_direct")
X = "9/10"
A = ["0", "1", "-1", "0", "1", "1"]                    # letters 0, 1, -1
B = ["-1/3", "1", "0", "-1/5", "2", "-1/2"]            # letters inside the circle |t| <= x
words = []
for w in range(1, 7):
    wa = A[:w] if A[w - 1] != "0" else A[:w - 1] + ["1"]
    wb = B[:w] if B[w - 1] != "0" else B[:w - 1] + ["2"]
    if w == 1:
        wa = ["1"]
    words += [(w, wa), (w, wb)]
words += [(6, ["1/3", "1", "0", "1/5", "2", "1/2"]),                 # three letters on the path
          (6, ["1/4+I/3", "1", "0", "-1/5+I/2", "2", "1/4-I/3"])]   # complex letters


def tok(s):
    if "I" not in s:
        return s
    body = s.replace("*I", "").replace("I/", "1/").replace("I", "1")
    k = max(i for i in range(1, len(body)) if body[i] in "+-")
    return body[:k] + "," + body[k:].lstrip("+")


def show(v):
    re = v.real.str(D, radius=False)
    if abs(v.imag) < arb(10) ** (-D):
        return re
    im = v.imag.str(D, radius=False)
    return re + (" - " + im[1:] if im.startswith("-") else " + " + im) + " I"


print("digits %d, x = %s" % (D, X))
for w, letters in words:
    best = 1e9
    for _ in range(5):
        t = time.process_time()
        v, r = G([rat(tok(a)) for a in letters], [0, X], digits=D)
        best = min(best, time.process_time() - t)
    out = subprocess.run([DRIVER, str(D), "3", X] + letters, capture_output=True, text=True).stdout.strip().split("\n")
    ctx.prec = int(3.33 * D) + 100
    g = common.parse_ginac(out[0])
    d = common.log10abs(v - g) - common.log10abs(v)
    print("weight %d  G(%s; %s)" % (w, ", ".join(letters), X))
    print("    value    %s" % show(v))
    print("    FrobInt %8.2f ms    GiNaC %10.2f ms    relative difference 1e%.0f" % (1e3 * best, float(out[1]), d))
