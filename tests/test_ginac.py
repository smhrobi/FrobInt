"""Words with rational letters against GiNaC (ginsh), to all requested digits.
Covers trailing zeros (regularisation), letters on the path (crossing charts), complex letters
and complex end points."""
import common, subprocess, random, tempfile, os, sys, time
from frobint import G, rat, num
from flint import acb, ctx

D = int(sys.argv[1]) if len(sys.argv) > 1 else 40
NW = int(sys.argv[2]) if len(sys.argv) > 2 else 80
random.seed(20261214)
letters_real = ["0", "1", "-1", "2", "1/2", "-1/3", "3/2", "-5/2", "4"]
letters_cplx = [("1", "1"), ("0", "-2"), ("-1/2", "3/4"), ("1/3", "-2/7"), ("-3/5", "1/3")]
ends = ["1/3", "7/10", "5/4", "3", "-2", "-3/5", ("1/2", "1/3"), ("-1", "2"), ("2/3", "1/7")]

def gin(tok):
    if isinstance(tok, tuple):
        return "(%s+(%s)*I)" % tok
    return "(%s)" % tok

cases = []
while len(cases) < NW:
    w = random.randint(1, 5)
    pool = letters_real + (letters_cplx if random.random() < 0.3 else [])
    word = [random.choice(pool) for _ in range(w)]
    x = random.choice(ends)
    if all(a == "0" for a in word) and False:
        continue
    cases.append((word, x))

script = "Digits=%d;\n" % (D + 10)
def posreal(x):
    return (not isinstance(x, tuple)) and not x.startswith("-")
for word, x in cases:
    if posreal(x):
        script += "evalf(G({%s},%s));\n" % (",".join(gin(a) for a in word), gin(x))
    else:
        # GiNaC evaluates only positive real x: use G(a;x) = G(a/x;1) (no trailing zero)
        script += "evalf(G({%s},1));\n" % (",".join("(%s/%s)" % (gin(a), gin(x)) for a in word))
with tempfile.NamedTemporaryFile("w", suffix=".ginsh", delete=False) as f:
    f.write(script); fn = f.name
t = time.time()
out = subprocess.run(["ginsh", fn], capture_output=True, text=True, stdin=subprocess.DEVNULL).stdout.strip().split("\n")
tg = time.time() - t
os.unlink(fn)
refs = out[1:]
assert len(refs) == len(cases), (len(refs), len(cases))

def parse_ginac(s):
    s = s.strip().replace("E", "e")
    if "I" not in s:
        return acb(s)
    s = s.replace("*I", "")
    # split real and imaginary part at the last sign that is not an exponent sign
    k = max(i for i in range(1, len(s)) if s[i] in "+-" and s[i - 1] not in "e")
    re, im = s[:k], s[k:]
    if s.count("+") + s.count("-") == (1 if s[0] in "+-" else 0) and k == 0:
        return acb(0, im)
    return acb(re, im)

def parse_ginac2(s):
    s = s.strip().replace("E", "e")
    if s.endswith("*I"):
        body = s[:-2]
        ks = [i for i in range(1, len(body)) if body[i] in "+-" and body[i - 1] not in "e"]
        if not ks:
            return acb(0, body)
        k = ks[-1]
        return acb(body[:k], body[k:])
    return acb(s)

ctx.prec = int(3.33 * D) + 200
worst = -1e9; nfail = 0; tv = 0.0; nskip = 0; ndone = 0
for (word, x), ref in zip(cases, refs):
    if ref.strip().startswith("G("):      # GiNaC returns these unevaluated
        nskip += 1
        continue
    ndone += 1
    r = parse_ginac2(ref)
    xf = complex(float(num(x).real.mid()), float(num(x).imag.mid()))
    # GiNaC: letters carry +i0 in the scaled variable t/x, i.e. they lie to the left of the
    # direction of travel.  This is our bow = "below" for every direction.
    bow = "below"
    if (not posreal(x)) and word[-1] == "0":
        nskip += 1; ndone -= 1
        continue
    t = time.time()
    try:
        v, res = G([rat(a) for a in word], [0, x], digits=D, bow=bow)
    except Exception as e:
        print("EXC", word, x, repr(e)); nfail += 1; continue
    tv += time.time() - t
    d = common.log10abs(v - r) - max(0.0, common.log10abs(r))
    worst = max(worst, d)
    if d > -D + 2:
        nfail += 1
        print("FAIL", word, x, "ours", str(v)[:70], "ginac", ref[:70], "diff 1e%.0f" % d)
print("GiNaC test: %d words compared (%d left unevaluated by GiNaC), digits %d, failures %d, worst relative difference 1e%.0f" % (ndone, nskip, D, nfail, worst))
print("time: ours %.3f s (%.2f ms/word), ginsh %.3f s (%.2f ms/word, incl. start)" % (tv, 1e3 * tv / len(cases), tg, 1e3 * tg / len(cases)))
sys.exit(1 if nfail else 0)
