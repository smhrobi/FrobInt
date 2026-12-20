(* kernels that are general rational expressions of the allowed functions (quotients of sums) *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Abs[val - ref]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 68], " diff ", ScientificForm[N[d, 3]]]];
ni[f_, {t_, a_, b_}] := NIntegrate[f, {t, a, b}, WorkingPrecision -> 45, PrecisionGoal -> 28, MaxRecursion -> 30];
k1 = 1/(1 + EllipticK[t]);
check["1/(1 + K(t)) vs NIntegrate", FrobInt[{ker[k1]}, {t, 1/4, 2/3}], ni[k1, {t, 1/4, 2/3}], 10^-25];
check["dlog[1 + K(t)] = Log difference", FrobInt[{dlog[1 + EllipticK[t]]}, {t, 1/4, 2/3}, "Digits" -> 40],
  Log[1 + EllipticK[2/3]] - Log[1 + EllipticK[1/4]], 10^-38];
k2 = (t + EllipticE[t])/(EllipticK[t] + 2 EllipticE[t] Sqrt[1 + t]);
check["quotient with K, E and a root vs NIntegrate", FrobInt[{ker[k2]}, {t, 1/4, 2/3}], ni[k2, {t, 1/4, 2/3}], 10^-25];
k3 = 1/(2 + (1 + t)^(1/3 + I/7) + t);
check["complex power inside a sum in the denominator", FrobInt[{ker[k3]}, {t, 1/4, 2}], ni[k3, {t, 1/4, 2}], 10^-25];
k4 = 1/(1 + t^(1/3) + BesselJ[0, t]);
check["base at a branch point: 1/(1 + t^(1/3) + J0(t)), 0 -> 1", FrobInt[{ker[k4]}, {t, 0, 1}], ni[k4, {t, 0, 1}], 10^-22];
k5 = Log[1 + t]/(t (1 + Log[1 + t]^2));
check["logarithms in numerator and denominator, base 0", FrobInt[{ker[k5]}, {t, 0, 2}], ni[k5, {t, 0, 2}], 10^-25];
k6 = 1/(EllipticK[t] (1 + t EllipticK[t]));
check["end at the logarithmic point of K: Int_0^1 1/(K (1 + t K))", FrobInt[{ker[k6]}, {t, 0, 9/10}], ni[k6, {t, 0, 9/10}], 10^-25];
inner[x_?NumericQ] := NIntegrate[k1, {t, 1/4, x}, WorkingPrecision -> 30, PrecisionGoal -> 20];
ref = NIntegrate[1/Sqrt[x (x + 4)] inner[x], {x, 1/4, 2/3}, WorkingPrecision -> 30, PrecisionGoal -> 16];
check["weight 2: G(sqrt, 1/(1 + K)) vs nested NIntegrate", FrobInt[{sqrt[t (t + 4)], ker[k1]}, {t, 1/4, 2/3}], ref, 10^-14];
tm = First@AbsoluteTiming[Do[FrobInt[{sqrt[t (t + 4)], ker[k1], -1}, {t, 1/4, 2/3}], {10}]]/10;
Print["time per call, weight 3 with 1/(1 + K(t)), 30 digits: ", Round[1000 tm, 0.1], " ms"];
FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
