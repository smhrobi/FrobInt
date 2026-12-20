(* Run from the source root in a fresh kernel. *)
Get[FileNameJoin[{Directory[], "mathematica", "FrobInt.wl"}]];
Print[FrobIntVersion];
v = FrobInt[{0, 1}, {t, 0, 1/2}, "Digits" -> 40];
Print[v];
Print[FrobIntInfo[]];

p = (1 - t^2) (1 - t^2/3);
e = FrobInt[{sqrt[p]}, {t, 0, 1}, "Digits" -> 40];
Print[e];
Print[FrobInt[{comb[-1, t]}, {t, 0, Infinity}]];

lower = FrobInt[{1}, {t, 0, 2}, "Bow" -> "Below"];
upper = FrobInt[{1}, {t, 0, 2}, "Bow" -> "Above"];
Print[{lower, upper}];
Print[FrobIntSeries[{0, 1}, {t, 0, 1}, 2]];

pathA = {{x, y}, {0, 0}, {1, 0}, {1, 1}};
pathB = {{x, y}, {0, 0}, {0, 1}, {1, 1}};
a = FrobInt[{form[{y, 0}]}, pathA];
b = FrobInt[{form[{y, 0}]}, pathB];
Print[{a, b}];

f = FrobInt[{0, 1/y}, {t, 0, x}];
Print[D[f, x]];
Print[FrobIntReduce[FrobIntD[f, y]]];
Print[FrobIntN[f, {x -> 1/2, y -> 1}, "Digits" -> 40]];
Print[FrobIntRecognize[FrobInt[{0, 1}, {t, 0, 1/2}],
                       {Pi^2, Log[2]^2}, "Digits" -> 60]];

g = FrobIntSystem[{{{1}}}, {-1}, {1}, {t, 0, 1}, "Order" -> 3];
a0 = {{0, 1}, {1/(4 t (1-t)), (2 t-1)/(t (1-t))}};
kp[x_] := (EllipticE[x] - (1-x) EllipticK[x])/(2 x (1-x));
initial = {EllipticK[1/4], kp[1/4]};
h = FrobIntSolve[a0 + eps IdentityMatrix[2]/(1+t), eps,
                 initial, {t, 1/4, 2/3}, "Order" -> 2];
Print[{g, h}];
FrobIntQuit[];

expected = Table[{Log[2]^j/j!}, {j, 0, 3}];
res = Join[{v - Log[2]^2/2 + Pi^2/12, e - EllipticK[1/3],
            lower - I Pi, upper + I Pi, a, b - 1},
           Flatten[g - expected], Flatten[h - Table[{EllipticK[2/3], kp[2/3]} Log[4/3]^j/j!,
                             {j, 0, 2}]]];
If[!TrueQ[Max[Abs[N[res, 28]]] < 10^-25], Exit[1]];
