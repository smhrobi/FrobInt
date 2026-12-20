(* FrobInt 2.1: algebraic functions defined by a polynomial equation (roots of cubics, ...) *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Abs[val - ref]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 66], " diff ", ScientificForm[N[d, 3]]]];
ni[f_, {t_, a_, b_}] := NIntegrate[f, {t, a, b}, WorkingPrecision -> 45, PrecisionGoal -> 28, MaxRecursion -> 30];
cub = u^3 + t u + 1;                        (* one real root for t > -1.89 *)
ur[tt_] := Root[#^3 + tt # + 1 &, 1];
al = "Algebraic" -> {u -> {cub, -0.7}};
check["root of a cubic in the kernel vs NIntegrate", FrobInt[{ker[1/(t + 2 + u)]}, {t, 1/2, 2}, al],
  ni[1/(t + 2 + ur[t]), {t, 1/2, 2}], 10^-25];
check["   a complex root of the same cubic", FrobInt[{ker[1/(t + 2 + u)]}, {t, 1/2, 2}, "Algebraic" -> {u -> {cub, 0.3 + 1.1 I}}],
  ni[1/(t + 2 + Root[#^3 + t # + 1 &, 3]), {t, 1/2, 2}], 10^-25];
check["dlog[u + 2] = Log difference", FrobInt[{dlog[u + 2]}, {t, 1/2, 2}, al, "Digits" -> 40],
  Log[ur[2] + 2] - Log[ur[1/2] + 2], 10^-38];
check["rational function of the root with a square root", FrobInt[{ker[(1 + u^2)/((t + u^5) Sqrt[t + 1])]}, {t, 1/2, 2}, al],
  ni[(1 + ur[t]^2)/((t + ur[t]^5) Sqrt[t + 1]), {t, 1/2, 2}], 10^-25];
inner[x_?NumericQ] := NIntegrate[1/(t + 2 + ur[t]), {t, 1/2, x}, WorkingPrecision -> 30, PrecisionGoal -> 20];
ref = NIntegrate[1/Sqrt[x (x + 4)] inner[x], {x, 1/2, 2}, WorkingPrecision -> 30, PrecisionGoal -> 16];
check["weight 2: G(sqrt, cubic root letter) vs nested NIntegrate", FrobInt[{sqrt[t (t + 4)], ker[1/(t + 2 + u)]}, {t, 1/2, 2}, al], ref, 10^-14];
check["quadratic relation u^2 = t(t+4) reproduces the sqrt letter",
  FrobInt[{ker[1/u], -1}, {t, 1/2, 2}, "Algebraic" -> {u -> {u^2 - t (t + 4), 1.5}}], FrobInt[{sqrt[t (t + 4)], -1}, {t, 1/2, 2}], 10^-28];
(* through the branch point region: path around the discriminant zero in the complex plane *)
va = FrobInt[{ker[1/(t + 2 + u)]}, {t, 1/2, 1 + I, 2}, al];
check["path through a complex point (same class)", va, FrobInt[{ker[1/(t + 2 + u)]}, {t, 1/2, 2}, al], 10^-28];
(* two variables *)
al2 = "Algebraic" -> {u -> {u^3 + x u + y, -0.7}};
u2[xx_, yy_] := Root[#^3 + xx # + yy &, 1];
check["two variables: dlog[u + 2] along two legs", FrobInt[{dlog[u + 2]}, {{x, y}, {1, 1}, {2, 1/2}, {3/2, 2}}, al2, "Digits" -> 40],
  Log[u2[3/2, 2] + 2] - Log[u2[1, 1] + 2], 10^-38];
tm = First@AbsoluteTiming[Do[FrobInt[{sqrt[t (t + 4)], ker[1/(t + 2 + u)], -1}, {t, 1/2, 2}, al], {10}]]/10;
Print["time per call, weight 3 with a cubic-root letter, 30 digits: ", Round[1000 tm, 0.1], " ms"];
FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
