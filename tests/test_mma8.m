(* local series at singular points (FrobIntSeries) and constants (FrobIntRecognize) *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Abs[val - ref]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 70], " diff ", ToString[N[d, 3], InputForm]]];
yes[name_, cond_] := (ntest++; If[!TrueQ[cond], nfail++];
  Print[If[TrueQ[cond], "ok   ", "FAIL "], name]);
q = t (t + 1) (t + 4) (t + 9); p = (1 - t^2) (1 - t^2/3);

(* 1. known expansions *)
s1 = FrobIntSeries[{0, 1}, {t, 0, 1}, 3, "Digits" -> 40];           (* -Li2(t) at t = 1, u = 1 - t *)
check["-Li2 at 1: constant -Pi^2/6", s1 /. Log[1 - t] -> 0 /. t -> 1, -Pi^2/6, 10^-38];
check["-Li2 at 1: coefficients", Norm[{Coefficient[s1 /. Log[1 - t] -> LL, LL] - (-(1 - t) - (1 - t)^2/2 - (1 - t)^3/3) /. t -> 1/3,
    (s1 /. Log[1 - t] -> 0) - (-Pi^2/6 + (1 - t) + (1 - t)^2/4 + (1 - t)^3/9) /. t -> 1/3}], 0, 10^-36];
check["-Li2 at 1: against the function", s1 /. t -> 99/100, -PolyLog[2, 99/100], 2 10^-8];
check["-Li2 at 1: order of the remainder", (s1 /. t -> 999/1000) + PolyLog[2, 999/1000], 0, 3 10^-12];
s2 = FrobIntSeries[{0, 1}, {t, 0}, 6, "Digits" -> 40];              (* around the base point *)
check["around the base point: -Sum t^n/n^2", s2 /. t -> 1/10, -Sum[(1/10)^n/n^2, {n, 1, 6}], 10^-38];
s3 = FrobIntSeries[{1, 0}, {t, 0}, 4, "Digits" -> 40];              (* Li2(t) + Log[t] Log[1 - t] *)
check["a logarithm at the base point", s3 /. t -> 1/100, PolyLog[2, 1/100] + Log[1/100] Log[99/100], 10^-9];
(* 2. a branch point of an elliptic curve *)
s4 = FrobIntSeries[{sqrt[p]}, {t, 0, 1}, 4, "Digits" -> 40];
check["elliptic integral at its branch point: K(1/3)", s4 /. t -> 1, EllipticK[1/3], 10^-38];
check["elliptic integral near the branch point", s4 /. t -> 999/1000, EllipticF[ArcSin[999/1000], 1/3], 10^-13];
yes["half-integer powers of the local variable", !FreeQ[s4, Power[1 - t, 1/2] | Sqrt[1 - t]] && FreeQ[s4, Log]];
(* 3. the series agrees with the function near the point, to the order asked for *)
near[name_, word_, spec_, n_, tt_, tol_, opts___] := Module[{s = FrobIntSeries[word, spec, n, "Digits" -> 40, opts], pts = Rest[spec]},
  check[name, s /. First[spec] -> tt, FrobInt[word, Append[Most[spec], tt], "Digits" -> 40, opts], tol]];
near["weight 3 with roots, end at a pole and branch point", {sqrt[q], -1, 0}, {t, 1/2, 0}, 3, 1/1000, 10^-10];
near["weight 3, elliptic letters, end at a branch point", {sqrt[q], comb[-2, q], nsqrt[t, q]}, {t, -1/2, -1}, 3, -999/1000, 10^-9];
near["a pole of a third-kind letter", {comb[2, q], sqrt[q]}, {t, 1, 2}, 3, 1999/1000, 10^-10];
near["regular end point (Taylor)", {sqrt[q], -1}, {t, 1, 2}, 6, 21/10, 10^-9];
near["a complex direction", {0, 1, sqrt[q]}, {t, 1/2 + I/2, 1}, 3, 1 + (I - 1)/2000, 10^-10];
near["a path with a corner", {comb[2, q], 0}, {t, 1, 1 + I, 2}, 3, 2 + (I - 1)/2000, 10^-10];
near["general power", {ker[t^(-2/3) (1 - t)^(1/5)], -1}, {t, 1/2, 1}, 2, 999/1000, 10^-7];
near["a period as kernel: K(t) at t = 1", {ker[EllipticK[t]], -1}, {t, 1/4, 1}, 2, 999/1000, 10^-7];
s5 = FrobIntSeries[{sqrt[(t + 1) (t + 2) (t + 3)], -1}, {t, 0, Infinity}, 3, "Digits" -> 40];
check["at infinity", s5 /. t -> 10^4, FrobInt[{sqrt[(t + 1) (t + 2) (t + 3)], -1}, {t, 0, 10^4}, "Digits" -> 40], 10^-12];
s6 = FrobIntSeries[{0, 1}, {t, 0, 1}, 2, "Bow" -> "Above"];
yes["the series does not depend on the side when the point is the end of the path", Chop[N[s6 - FrobIntSeries[{0, 1}, {t, 0, 1}, 2]] /. t -> 0.9, 10^-20] == 0];

(* 4. constants *)
r1 = FrobIntRecognize[FrobInt[{0, 0, 1}, {t, 0, 1}], {Zeta[3], Pi^2 Log[2], Log[2]^3}];
yes["G(0,0,1;1) = -Zeta(3)", r1["closedForm"] === -Zeta[3] && r1["confirmed"]];
r2 = FrobIntRecognize[FrobInt[{0, 1, -1}, {t, 0, 1}], FrobIntConstants[3]];
yes["G(0,1,-1;1) in the constants of weight 3", r2["confirmed"] &&
   Abs[N[r2["closedForm"] - FrobIntN[FrobInt[{0, 1, -1}, {t, 0, 1}], "Digits" -> 50], 40]] < 10^-38];
r3 = FrobIntRecognize[FrobInt[{0, 0, 1, -1}, {t, 0, 1}], FrobIntConstants[4], "Digits" -> 80];
yes["a constant of weight 4: G(0,0,1,-1;1) = (19 Pi^4 - 2520 Zeta(3) Log 2)/1440", r3["confirmed"] &&
   Simplify[r3["closedForm"] - (19 Pi^4 - 2520 Log[2] Zeta[3])/1440] === 0];
r3b = FrobIntRecognize[FrobInt[{0, 1, 0, -1}, {t, 0, 1}] + FrobInt[{0, 0, -1, 1}, {t, 0, 1}], FrobIntConstants[4], "Digits" -> 100];
yes["a sum of two constants of weight 4", r3b["confirmed"] && Abs[N[r3b["closedForm"] -
     FrobIntN[FrobInt[{0, 1, 0, -1}, {t, 0, 1}] + FrobInt[{0, 0, -1, 1}, {t, 0, 1}], "Digits" -> 60], 50]] < 10^-48];
r4 = FrobIntRecognize[FrobInt[{nsqrt[t^2, p]}, {t, 0, 1}], {EllipticK[1/3], EllipticE[1/3]}];
yes["a second-kind integral in K and E", r4["confirmed"] && Simplify[r4["closedForm"] - 3 (EllipticK[1/3] - EllipticE[1/3])] === 0];
a5 = sqrt[p]; b5 = nsqrt[t^2, p]; pth = {t, 0, 1};
r5 = FrobIntRecognize[FrobInt[{a5, a5, b5}, pth] + FrobInt[{a5, b5, a5}, pth] + FrobInt[{b5, a5, a5}, pth],
   {FrobInt[{a5}, pth]^2 FrobInt[{b5}, pth], FrobInt[{a5}, pth]^3, FrobInt[{a5}, pth] FrobInt[{b5}, pth]^2}, "Digits" -> 50];
yes["elliptic constants of weight 3 through periods (shuffle)", r5["confirmed"] && (r5["relation"] === {2, -1, 0, 0} || r5["relation"] === {-2, 1, 0, 0})];
r5b = Quiet[FrobIntRecognize[FrobInt[{a5, a5, b5}, pth], {EllipticK[1/3]^3, EllipticK[1/3]^2 EllipticE[1/3], Pi EllipticK[1/3], Pi^2}, "Digits" -> 50]];
yes["an accidental relation with large integers is rejected by the check with more digits", r5b === $Failed];
r6 = Quiet[FrobIntRecognize[FrobInt[{sqrt[q]}, {t, 0, 1/2}], {Pi, Log[2], 1}]];
yes["no relation: failure", r6 === $Failed];
yes["constants of weight 4", Length[FrobIntConstants[4]] == 5];
yes["constants with weights given", FrobIntConstants[{{EllipticK[1/3], 1}, {EllipticE[1/3], 1}, {Pi, 1}}, 2] ===
   Sort[{EllipticK[1/3]^2, EllipticK[1/3] EllipticE[1/3], EllipticE[1/3]^2, Pi EllipticK[1/3], Pi EllipticE[1/3], Pi^2}]];
(* the constant term of a series is the regularised value at the point *)
check["constant term of a series = value at the singular point", s4 /. t -> 1, FrobInt[{sqrt[p]}, {t, 0, 1}, "Digits" -> 40], 10^-38];

FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
