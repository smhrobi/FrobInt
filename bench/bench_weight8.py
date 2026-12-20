"""GPLs of weight 8: the same words with FrobInt and with GiNaC, one core each, CPU time.
usage: bench_weight8.py [frobint|ginac] digits ... [--case X] [--limit seconds (GiNaC)]"""
import sys, os, time, subprocess, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests"))
import common
from frobint import G, rat
from flint import acb

# name, letters, x
CASES = [
    ("A  all letters outside |t| <= x", ["-2", "3", "-1", "2", "-3", "4", "-5", "1"], "1/2"),
    ("B  letters 0, 1, -1 (an HPL)", ["0", "1", "-1", "0", "1", "1", "0", "-1"], "9/10"),
    ("C  one letter inside", ["-1/3", "1", "0", "2", "-1", "0", "3", "-2"], "9/10"),
    ("C2 two letters inside", ["-1/3", "1", "0", "-1/5", "2", "-1", "0", "3"], "9/10"),
    ("D  three letters inside", ["-1/3", "1", "0", "-1/5", "2", "-1", "0", "-1/2"], "9/10"),
    ("E  three letters on the path", ["1/3", "1", "0", "1/5", "2", "-1", "0", "1/2"], "9/10"),
    ("F  complex letters inside", ["1/4+1/3*I", "1", "0", "-1/5+1/2*I", "2", "-1", "0", "1/4-1/3*I"], "9/10"),
]


def cnum(s):
    """'a+b*I' -> token of the engine"""
    if "I" not in s:
        return s
    body = s.replace("*I", "")
    k = max(i for i in range(1, len(body)) if body[i] in "+-")
    return body[:k] + "," + body[k:].lstrip("+")


def frobint_time(letters, x, D):
    reps = 3 if D <= 300 else 1
    best = 1e9
    for _ in range(reps):
        t = time.process_time()                    # CPU time, as the timer of ginsh
        v, r = G([rat(cnum(a)) for a in letters], [0, x], digits=D)
        best = min(best, time.process_time() - t)
    assert r.log10_error < -D, (letters, D, r.log10_error)
    return best, v


def ginac(letters, x, D, limit):
    """time (ginsh's own timer) and value, from two processes that run side by side"""
    expr = "G({%s},%s)" % (",".join(letters), x)
    fns, procs = [], []
    for body in ("time(evalf(%s));" % expr, "evalf(%s);" % expr):
        with tempfile.NamedTemporaryFile("w", suffix=".ginsh", delete=False) as f:
            f.write("Digits=%d;\n%s\n" % (D, body)); fns.append(f.name)
        procs.append(subprocess.Popen(["ginsh", fns[-1]], stdout=subprocess.PIPE, text=True,
                                      stdin=subprocess.DEVNULL))
    try:
        outs = [p.communicate(timeout=limit + 5)[0].strip().split("\n") for p in procs]
        return float(outs[0][-1].rstrip("s")), common.parse_ginac(outs[1][-1])
    except subprocess.TimeoutExpired:
        for p in procs:
            p.kill()
        return None, None
    finally:
        for f in fns:
            os.unlink(f)


if __name__ == "__main__":
    args = sys.argv[1:]
    limit = 600
    if "--limit" in args:
        k = args.index("--limit"); limit = int(args[k + 1]); del args[k:k + 2]
    only = None
    if "--case" in args:
        k = args.index("--case"); only = args[k + 1]; del args[k:k + 2]
    mode = args[0]
    DS = [int(a) for a in args[1:]]
    from flint import ctx
    for name, letters, x in CASES:
        if only and not name.startswith(only):
            continue
        for D in DS:
            if mode == "frobint":
                tm, v = frobint_time(letters, x, D)
                print("%-34s D=%-5d FrobInt %10.2f ms   %s" % (name, D, 1e3 * tm, v.str(25, radius=False)), flush=True)
            else:
                ctx.prec = int(3.33 * D) + 100
                tm, v = ginac(letters, x, D, limit)
                if tm is None:
                    print("%-34s D=%-5d GiNaC   more than %d s" % (name, D, limit), flush=True)
                else:
                    w, r = frobint_time(letters, x, D)[1], None
                    d = common.log10abs(v - w) - common.log10abs(w)
                    print("%-34s D=%-5d GiNaC   %10.2f ms   %s   log10 rel diff to FrobInt %.0f"
                          % (name, D, 1e3 * tm, v.str(25, radius=False), d), flush=True)
