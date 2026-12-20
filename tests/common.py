import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
if os.environ.get("FROBINT_PYLIB"):            # a folder with python-flint, if it is not installed
    sys.path.insert(0, os.environ["FROBINT_PYLIB"])
sys.path.insert(0, os.path.join(HERE, "..", "engine_py"))


def log10abs(x):
    """log10 |x| as a float, valid far below the double range; -1e9 for an exact zero."""
    import math
    from flint import arb
    a = abs(x)
    if a == 0:
        return -1.0e9
    try:
        return float(a.upper().log().mid()) / math.log(10)
    except Exception:
        return -1.0e9


def parse_ginac(s):
    """a number printed by ginsh ('a', 'a+b*I', 'b*I', with E exponents) -> acb"""
    from flint import acb
    s = s.strip().replace("E", "e")
    if s.endswith("*I"):
        body = s[:-2]
        ks = [i for i in range(1, len(body)) if body[i] in "+-" and body[i - 1] not in "e"]
        if not ks:
            return acb(0, body)
        k = ks[-1]
        return acb(body[:k], body[k:])
    return acb(s)
