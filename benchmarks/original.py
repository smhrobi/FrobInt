"""Direct FrobInt 2.5 reference. Run from P at the given target using the FS1 production adapter.
Usage: original.py KEY 8/13 2/7 X Z DIGITS_MINUS_FOUR OUTPUT_PREFIX
"""

import os as _os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    _os.environ.setdefault(_v, "1")
import sys, time, os
from fractions import Fraction as Fr

HERE = os.environ["FROBINT_CANON26"] + "/FS1/code"
import frobint

print("Original engine:", frobint.__file__, flush=True)
sys.path.insert(0, os.path.join(HERE, "eng"))
sys.path.insert(1, HERE)
import flint
from flint import acb, ctx as fctx
import fi4_period as FP, fi_adapter as A, g1_line_ref as G1

FI = FP.FI
a = sys.argv[1:]
if len(a) != 7 or tuple(map(Fr, a[1:3])) != (Fr(8, 13), Fr(2, 7)):
    raise ValueError("the reference starts at P")
if FI is not frobint:
    raise RuntimeError("incorrect reference module")
key = a[0]
p1 = (Fr(a[3]), Fr(a[4]))
digits = int(a[5])
out = a[6]
t0 = time.time()
flint.ctx.prec = int(max(digits, 45) * 3.33) + 128
cl = A.Closure(key, targets=G1.targets_of(key, "own"))
cs = G1.corner_patch(cl)
if cs["missing_nonzero"]:
    G1.gpl_patch(cl, cs["missing_nonzero"])
start = cl.start_vector()
import fi4_matsys

H = fi4_matsys.MSystem(cl)
tb = time.time() - t0
pe = 320 if any(len(K["cols"]) >= 4 for K in H.cores.values()) else 64
D = digits + 4
prec = int(D * FI.LOG2_10) + pe
fctx.prec = max(fctx.prec, prec + 64)
h, logd = H.h_at_P(start, prec + 64)
logs = [logd[f] for f in H.radicands]
PhiS = {
    s: [[acb(1 if i == j else 0) for j in range(d["r"])] for i in range(d["r"])]
    for s, d in H.atomsys.items()
}
PsiS = {
    s: [[acb(1 if i == j else 0) for j in range(d["r"])] for i in range(d["r"])]
    for s, d in H.atomsys.items()
}
P0 = (Fr(8, 13), Fr(2, 7))
t1 = time.time()
rads, letters, rows, mat, aux = H.segment(P0, p1, PhiS, PsiS)
t2 = time.time()
res = FI.evaluate(
    rads,
    letters,
    rows,
    ["0", "1"],
    digits=D,
    init=h,
    init_logs=logs,
    bow=A._bow_for(P0, p1),
    guard_bits=pe,
    mat=mat,
)
t3 = time.time()
for s, (iphi, ipsi, r) in aux.items():
    PhiS[s] = res.matW[iphi]
logd2 = {f: res.logs[r] for r, f in enumerate(H.radicands)}
Y = H.Y_from_h(res.values, p1[0], p1[1], logd2, PhiS)
M = A.decode(H.cl, p1[0], p1[1], Y)
t4 = time.time()
assert res.values
hdr = (
    "%s piece P -> %s at D = %d: system build %.1f s | piece input (H.segment) %.1f s | engine %.1f s (%d steps: %s) | "
    "decode %.2f s\n"
    % (key, p1, D, tb, t2 - t1, t3 - t2, len(res.steps), [st[0] for st in res.steps], t4 - t3)
)
with open(out, "x") as handle:
    handle.write(hdr)
print(hdr)
import json

with open(out + ".json", "x") as f:
    json.dump(
        {
            g: {
                str(k): [v.real.mid().str(64, radius=False), v.imag.mid().str(64, radius=False)]
                for k, v in row.items()
            }
            for g, row in M.items()
        },
        f,
    )
print(len(M), sum(len(row) for row in M.values()), res.log10_error, flush=True)
