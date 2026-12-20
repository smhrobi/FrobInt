(* Mathematica interface of FrobInt: letters, normal form, engine calls *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Abs[val - ref]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 62], " diff ", ScientificForm[N[d, 3]]]];
p1 = (t + 2) (t + 5); p2 = (t + 3) (t + 7); q4 = t (t + 4) (t + 1) (t + 9);
(* 1. values of FrobGGPL 0.2 *)
check["W1", FrobInt[{sqrt[p1], sqrt[p2]}, {t, 1/2, 2}], 0.04227690604638935949202366746112480`34, 10^-30];
check["W2", FrobInt[{sqrt[p1], -1, 0, sqrt[p2]}, {t, 1/2, 2}], 0.003416659465337141485648339679077981`34, 10^-30];
check["W3", FrobInt[{comb[-1, q4], sqrt[q4]}, {t, 0, 1/2}], 0.01873867020805444853`20, 10^-18];
check["W4", FrobInt[{comb[2, q4], -1, sqrt[q4]}, {t, 0, 1/2}], -0.00184334140746508567`20, 10^-19];
(* 2. closed forms and options *)
check["Log", FrobInt[{0}, {t, 0, 1/3}, "Digits" -> 50], Log[1/3], 10^-48];
check["asin, 200 digits", FrobInt[{sqrt[1 - t^2]}, {t, 0, 1/2}, "Digits" -> 200], Pi/6, 10^-198];
check["K(1/3) with end point at the branch point", FrobInt[{sqrt[(1 - t^2) (1 - t^2/3)]}, {t, 0, 1}, "Digits" -> 60],
  EllipticK[1/3], 10^-58];
check["pole on the path, below - above",
  FrobInt[{comb[2, (t + 1) (t + 5)]}, {t, 1/2, 3}, "Bow" -> "Below"] -
   FrobInt[{comb[2, (t + 1) (t + 5)]}, {t, 1/2, 3}, "Bow" -> "Above"], 2 Pi I/Sqrt[21], 10^-28];
(* 3. general kernels against NIntegrate *)
k1 = (t^2 + 5 t + 5)/((t + 1) (t + 2)) 1/Sqrt[t (t + 4)];
check["ker[rational/Sqrt] vs NIntegrate", FrobInt[{ker[k1]}, {t, 1/3, 2}],
  NIntegrate[k1, {t, 1/3, 2}, WorkingPrecision -> 40, PrecisionGoal -> 25], 10^-22];
k2 = (1 + Sqrt[t + 1])/(t + 3 + Sqrt[t + 1] Sqrt[t + 2]);
check["ker[two roots in the denominator] vs NIntegrate", FrobInt[{ker[k2]}, {t, 1/3, 2}],
  NIntegrate[k2, {t, 1/3, 2}, WorkingPrecision -> 40, PrecisionGoal -> 25], 10^-22];
(* 4. dlog letters: weight one = Log of the argument *)
f1 = (t + 2 - Sqrt[t (t + 4)])/(t + 2 + Sqrt[t (t + 4)]);
check["dlog[(P - Sqrt R)/(P + Sqrt R)]", FrobInt[{dlog[f1]}, {t, 1/3, 2}, "Digits" -> 40],
  Log[f1 /. t -> 2] - Log[f1 /. t -> 1/3], 10^-38];
f2 = (Sqrt[t + 4] - Sqrt[t + 1])/(Sqrt[t + 4] + Sqrt[t + 1]);
check["dlog[(Sqrt a - Sqrt b)/(Sqrt a + Sqrt b)]", FrobInt[{dlog[f2]}, {t, 1/3, 2}, "Digits" -> 40],
  Log[f2 /. t -> 2] - Log[f2 /. t -> 1/3], 10^-38];
f3 = (1 + I Sqrt[t (3 - t)])/(1 - I Sqrt[t (3 - t)]);
check["dlog[phase letter]", FrobInt[{dlog[f3]}, {t, 1/3, 2}, "Digits" -> 40],
  Log[f3 /. t -> 2] - Log[f3 /. t -> 1/3], 10^-38];
(* 5. weight two with dlog letters against a nested NIntegrate *)
kk1 = FrobIntKernel[dlog[f1], t];
kk2 = FrobIntKernel[dlog[f2], t];
inner[x_?NumericQ] := NIntegrate[kk2, {t, 1/3, x}, WorkingPrecision -> 30, PrecisionGoal -> 18];
ref = NIntegrate[(kk1 /. t -> x) inner[x], {x, 1/3, 2}, WorkingPrecision -> 30, PrecisionGoal -> 15];
check["weight 2, two dlog letters, vs nested NIntegrate", FrobInt[{dlog[f1], dlog[f2]}, {t, 1/3, 2}], ref, 10^-13];
(* 6. several words at once *)
ws = {{sqrt[p1], -1, sqrt[p2]}, {-1, sqrt[p2]}, {dlog[f2], sqrt[p1], -1, sqrt[p2]}};
all = FrobInt[ws, {t, 1/2, 2}];
Do[check["word set " <> ToString[i], all[[i]], FrobInt[ws[[i]], {t, 1/2, 2}], 10^-28], {i, 3}];
Print[FrobIntInfo[]];
(* 6b. values at all points of a path, and a system against explicit words *)
tab = FrobInt[{sqrt[p1], -1, sqrt[p2]}, {t, 1/2, 1, 3/2, 2}, "AllPoints" -> True];
check["all points of a path", tab[[3]], FrobInt[{sqrt[p1], -1, sqrt[p2]}, {t, 1/2, 3/2}], 10^-28];
M1 = {{1, 2}, {0, -1}}; M2 = {{0, 1}, {3, 1}}; g0 = {2, 5}; Ms = {M1, M2}; ls = {-1, sqrt[p1]};
sys = FrobIntSystem[Ms, ls, g0, {t, 1/2, 2}, "Order" -> 3];
Do[check["system, order " <> ToString[k],
   Norm[sys[[k + 1]] - Sum[FrobInt[ls[[w]], {t, 1/2, 2}] (Dot @@ Ms[[w]]) . g0, {w, Tuples[{1, 2}, k]}]], 0, 10^-27],
  {k, 1, 3}];
(* 6b2. coefficients and letters that are not binary fractions keep all digits *)
cc = 1/3 + I/7;
sysc = FrobIntSystem[{{{cc}}}, {-1}, {1}, {t, 0, 1}, "Order" -> 3, "Digits" -> 50];
check["system with the coefficient 1/3 + I/7, 50 digits",
  Norm[Flatten[sysc] - Table[Log[2]^k cc^k/k!, {k, 0, 3}]], 0, 10^-48];
check["complex letter I/3, 60 digits", FrobInt[{I/3}, {t, 0, 1}, "Digits" -> 60], Log[1 - 1/(I/3)], 10^-58];
check["complex letters I/3, 1/7 - I/3, 60 digits", FrobInt[{I/3, 1/7 - I/3}, {t, 0, 1}, "Digits" -> 60],
  NIntegrate[Log[1 - s/(1/7 - I/3)]/(s - I/3), {s, 0, 1}, WorkingPrecision -> 90, PrecisionGoal -> 64,
    MaxRecursion -> 30], 10^-58];
(* 6c. infinity *)
check["end point Infinity: Pi", FrobInt[{comb[-1, t]}, {t, 0, Infinity}, "Digits" -> 40], Pi, 10^-38];
check["end point Infinity: 2 R_F(1,2,3)", FrobInt[{sqrt[(t + 1) (t + 2) (t + 3)]}, {t, 0, Infinity}, "Digits" -> 40],
  2 CarlsonRF[1, 2, 3], 10^-38];
check["end point -Infinity", FrobInt[{sqrt[(t - 1) (t - 2) (t - 3) (t - 4)]}, {t, 0, -Infinity}, "Digits" -> 40],
  -NIntegrate[1/Sqrt[(t + 1) (t + 2) (t + 3) (t + 4)], {t, 0, Infinity}, WorkingPrecision -> 60, PrecisionGoal -> 40], 10^-36];
(* 7. timing of repeated calls *)
tm = First@AbsoluteTiming[Do[FrobInt[{sqrt[p1], -1, 0, sqrt[p2]}, {t, 1/2, 2}], {20}]]/20;
Print["time per call of W2 at 30 digits through the interface: ", Round[1000 tm, 0.01], " ms"];
FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
