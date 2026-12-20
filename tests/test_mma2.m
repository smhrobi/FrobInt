(* FrobInt 2.1 from Mathematica: general powers, holonomic kernels, several variables *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Abs[val - ref]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 66], " diff ", ScientificForm[N[d, 3]]]];
ni[f_, {t_, a_, b_}] := NIntegrate[f, {t, a, b}, WorkingPrecision -> 45, PrecisionGoal -> 28, MaxRecursion -> 30];

(* ---- A. general powers *)
check["Beta(1/3, 6/5) from ker[t^(-2/3) (1-t)^(1/5)]", FrobInt[{ker[t^(-2/3) (1 - t)^(1/5)]}, {t, 0, 1}, "Digits" -> 40],
  Beta[1/3, 6/5], 10^-38];
check["2F1 by its Euler integral, numeric exponents", FrobInt[{ker[t^(-0.7) (1 - t)^(0.4) (1 + 2 t)^(-0.3)]}, {t, 0, 1}],
  Beta[3/10, 14/10] Hypergeometric2F1[3/10, 3/10, 17/10, -2], 10^-28];
k1 = 1/(1 + (1 + t)^(1/3) + t (2 + t)^(1/2));
check["cube root and square root in a denominator vs NIntegrate", FrobInt[{ker[k1]}, {t, 1/3, 2}], ni[k1, {t, 1/3, 2}], 10^-25];
k2 = (1 + t^2)^(1/5 + I/3)/(t + 3);
check["complex power vs NIntegrate", FrobInt[{ker[k2]}, {t, 1/3, 2}], ni[k2, {t, 1/3, 2}], 10^-25];
f1 = (1 + (1 + t)^(1/3))/(3 - (1 + t)^(2/3));
check["dlog of a function with cube roots", FrobInt[{dlog[f1]}, {t, 1/3, 2}, "Digits" -> 40],
  Log[f1 /. t -> 2] - Log[f1 /. t -> 1/3], 10^-38];
w = {ker[k1], -1, ker[(1 + t)^(-2/3)]};
inner1[x_?NumericQ] := NIntegrate[(1 + t)^(-2/3), {t, 1/3, x}, WorkingPrecision -> 30, PrecisionGoal -> 20];
ref = NIntegrate[1/(1 + x) inner1[x], {x, 1/3, 2}, WorkingPrecision -> 30, PrecisionGoal -> 16];
check["weight 2 with a cube root vs nested NIntegrate", FrobInt[{-1, ker[(1 + t)^(-2/3)]}, {t, 1/3, 2}], ref, 10^-14];

(* ---- B. holonomic functions as kernels *)
check["Int K(t), base at 0", FrobInt[{ker[EllipticK[t]]}, {t, 0, 1/2}, "Digits" -> 40],
  2 (EllipticE[1/2] - (1/2) EllipticK[1/2]), 10^-38];
check["Int_0^1 K = 2", FrobInt[{ker[EllipticK[t]]}, {t, 0, 1}, "Digits" -> 40], 2, 10^-38];
k3 = EllipticK[t^2/(1 + t)]/Sqrt[t + 2];
check["K of a rational argument times a root vs NIntegrate", FrobInt[{ker[k3]}, {t, 1/5, 4/5}], ni[k3, {t, 1/5, 4/5}], 10^-25];
check["1/(t(1-t)K^2) = -(4/Pi) d(K(1-t)/K(t))", FrobInt[{ker[1/(t (1 - t) EllipticK[t]^2)]}, {t, 1/4, 2/3}],
  -(4/Pi) (EllipticK[1/3]/EllipticK[2/3] - EllipticK[3/4]/EllipticK[1/4]), 10^-28];
check["Log as a kernel: Int_0^x Log(1+t)/t = -Li2(-x)", FrobInt[{ker[Log[1 + t]/t]}, {t, 0, 3/2}, "Digits" -> 40],
  -PolyLog[2, -3/2], 10^-38];
k4 = Hypergeometric2F1[1/3, 1/2, 5/4, t] EllipticE[t/2]/(1 + t);
check["2F1 times E vs NIntegrate", FrobInt[{ker[k4]}, {t, 1/5, 4/5}], ni[k4, {t, 1/5, 4/5}], 10^-25];
check["Bessel: Int_0^10 J0(t) J1(t) dt = (1 - J0(10)^2)/2", FrobInt[{ker[BesselJ[0, t] BesselJ[1, t]]}, {t, 0, 10}],
  (1 - BesselJ[0, 10]^2)/2, 10^-27];
check["Exp: Int_0^2 t Exp[-t^2] = (1 - Exp[-4])/2", FrobInt[{ker[t Exp[-t^2]]}, {t, 0, 2}], (1 - Exp[-4])/2, 10^-28];
check["dlog of an elliptic function: Log K(2/3) - Log K(1/4)", FrobInt[{dlog[EllipticK[t]]}, {t, 1/4, 2/3}],
  Log[EllipticK[2/3]] - Log[EllipticK[1/4]], 10^-28];
inner2[x_?NumericQ] := NIntegrate[EllipticK[t], {t, 1/4, x}, WorkingPrecision -> 30, PrecisionGoal -> 20];
ref = NIntegrate[1/Sqrt[x (x + 4)] inner2[x], {x, 1/4, 3/4}, WorkingPrecision -> 30, PrecisionGoal -> 16];
check["weight 2: G(sqrt, K) vs nested NIntegrate", FrobInt[{sqrt[t (t + 4)], ker[EllipticK[t]]}, {t, 1/4, 3/4}], ref, 10^-14];

(* ---- C. several variables *)
P0 = {1/3, 1/2}; P1 = {2/3, 3/4}; z0 = 1/6; z1 = 1/2;
li = -PolyLog[2, z1] + PolyLog[2, z0] - Log[1 - z0] Log[z1/z0];
v1 = FrobInt[{dlog[x y], dlog[1 - x y]}, {{x, y}, P0, P1}, "Digits" -> 40];
check["Li2(x y) in two variables, straight line", v1, li, 10^-38];
v2 = FrobInt[{dlog[x y], dlog[1 - x y]}, {{x, y}, P0, {2/3, 1/2}, P1}, "Digits" -> 40];
check["   the same along two legs (path independence)", v2, li, 10^-38];
v3 = FrobInt[{dlog[x y], dlog[1 - x y]}, {{x, y}, P0, {1/5, 9/10}, {1/2, 1/7}, P1}, "Digits" -> 40];
check["   the same along three legs", v3, li, 10^-38];
r1 = (1 - Sqrt[1 - 4 x y])/(1 + Sqrt[1 - 4 x y]); r2 = (Sqrt[x + 1] - Sqrt[y + 2])/(Sqrt[x + 1] + Sqrt[y + 2]);
Q0 = {1/10, 1/5}; Q1 = {1/3, 1/2};
check["dlog with a two-variable root, weight 1", FrobInt[{dlog[r1]}, {{x, y}, Q0, Q1}, "Digits" -> 40],
  Log[r1 /. Thread[{x, y} -> Q1]] - Log[r1 /. Thread[{x, y} -> Q0]], 10^-38];
ws = {dlog[r1], dlog[r2], dlog[x + y]};
line = Thread[{x, y} -> Q0 + s (Q1 - Q0)];
one = FrobInt[{dlog[r1 /. line], dlog[r2 /. line], dlog[(x + y) /. line]}, {s, 0, 1}, "Digits" -> 40];
check["weight 3, three roots in two variables = its pullback to the line", FrobInt[ws, {{x, y}, Q0, Q1}, "Digits" -> 40], one, 10^-38];
(* symmetric combination is path independent *)
sy[path_] := Module[{a = FrobInt[{{dlog[r1], dlog[r2]}, {dlog[r2], dlog[r1]}}, path, "Digits" -> 40]}, Total[a]];
pr = (Log[r1 /. Thread[{x, y} -> Q1]] - Log[r1 /. Thread[{x, y} -> Q0]]) (Log[r2 /. Thread[{x, y} -> Q1]] - Log[r2 /. Thread[{x, y} -> Q0]]);
check["shuffle in two variables, straight line", sy[{{x, y}, Q0, Q1}], pr, 10^-38];
check["shuffle in two variables, two legs (roots continued over the corner)", sy[{{x, y}, Q0, {1/3, 1/5}, Q1}], pr, 10^-38];
(* a form letter and a holonomic function of two variables *)
fK = {y EllipticK[x y], x EllipticK[x y]};        (* = K(z) dz, z = x y *)
check["form letter with K(x y): Int K(z) dz", FrobInt[{form[fK]}, {{x, y}, P0, P1}],
  2 (EllipticE[z1] - (1 - z1) EllipticK[z1]) - 2 (EllipticE[z0] - (1 - z0) EllipticK[z0]), 10^-28];
(* three variables *)
R0 = {1/2, 1/3, 1/5}; R1 = {3/4, 2/3, 1/2}; f3 = (x + y z - Sqrt[x^2 + y z + 1])/(x + y z + Sqrt[x^2 + y z + 1]);
check["three variables, dlog with a root", FrobInt[{dlog[f3]}, {{x, y, z}, R0, {1, 1/3, 1/4}, R1}, "Digits" -> 40],
  Log[f3 /. Thread[{x, y, z} -> R1]] - Log[f3 /. Thread[{x, y, z} -> R0]], 10^-38];
(* a system in two variables: g = x^(a eps) (1 - x y)^(b eps) r1^(c eps) *)
gx[e_] := Series[(x/Q0[[1]])^(2 e) ((1 - x y)/(1 - Q0[[1]] Q0[[2]]))^(-e) (r1/(r1 /. Thread[{x, y} -> Q0]))^(3 e) /. Thread[{x, y} -> Q1], {e, 0, 3}];
sys = FrobIntSystem[{{{2}}, {{-1}}, {{3}}}, {dlog[x], dlog[1 - x y], dlog[r1]}, {1}, {{x, y}, Q0, {1/4, 1/4}, Q1}, "Order" -> 3, "Digits" -> 40];
check["system in two variables against its closed form", Norm[Flatten[sys] - CoefficientList[Normal[gx[e]], e]], 0, 10^-36];
tm = First@AbsoluteTiming[Do[FrobInt[ws, {{x, y}, Q0, Q1}], {10}]]/10;
Print["time per call, weight 3 with three roots in two variables, 30 digits: ", Round[1000 tm, 0.1], " ms"];
tm = First@AbsoluteTiming[Do[FrobInt[{sqrt[t (t + 4)], ker[EllipticK[t]], -1}, {t, 1/4, 3/4}], {10}]]/10;
Print["time per call, weight 3 with K, a root and a pole, 30 digits: ", Round[1000 tm, 0.1], " ms"];
FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
