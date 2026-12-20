(* FrobInt: normal form, derivatives, local series, constants.   Run:  math -script properties.m *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
show[lhs_String, rhs_] := Print[lhs, "\n   = ", ToString[rhs, InputForm, NumberMarks -> False], "\n"];
(* for the display of a series: simple fractions as fractions, other numbers with 12 digits *)
nice[s_] := s /. c_Real :> With[{r = Rationalize[c, 10^-25]}, If[Denominator[r] < 1000, r, N[c, 12]]];
q = t (t + 1) (t + 4) (t + 9);                 (* an elliptic curve y^2 = q *)

Print["--- 1. normal form\n"];
show["FrobIntKernelReduce[nsqrt[t^4, q], t]", FrobIntKernelReduce[nsqrt[t^4, q], t]];
w = FrobInt[{nsqrt[t^4, q], -1}, {t, 1, x}];
show["FrobIntReduce[FrobInt[{nsqrt[t^4, q], -1}, {t, 1, x}]]", FrobIntReduce[w]];
show["the same value: | original - normal form | at x = 3, with 40 digits",
  If[Abs[FrobIntN[w - FrobIntReduce[w], x -> 3, "Digits" -> 40]] < 10^-38, "below 10^-38", "DIFFERENT"]];
show["zero is seen as zero:\nFrobIntReduce[FrobInt[{ker[1/((t+1)(t+2))], sqrt[q]}, {t,1,x}] - FrobInt[{-1, sqrt[q]}, {t,1,x}] + FrobInt[{-2, sqrt[q]}, {t,1,x}]]",
  FrobIntReduce[FrobInt[{ker[1/((t + 1) (t + 2))], sqrt[q]}, {t, 1, x}] - FrobInt[{-1, sqrt[q]}, {t, 1, x}] + FrobInt[{-2, sqrt[q]}, {t, 1, x}]]];

Print["--- 2. derivative with respect to a parameter\n"];
g = FrobInt[{0, 1/y}, {t, 0, x}];              (* -Li2(x y) *)
show["FrobIntReduce[FrobIntD[FrobInt[{0, 1/y}, {t, 0, x}], y]]", FrobIntReduce[FrobIntD[g, y]]];
e1 = FrobInt[{sqrt[t (t - 1) (t - lam)]}, {t, 0, x}];
show["Picard-Fuchs operator on the elliptic integral I(dt/y; 0 -> x), y^2 = t (t-1) (t-lam):\nFrobIntReduce[lam (lam-1) FrobIntD[FrobIntD[e1, lam], lam] + (2 lam - 1) FrobIntD[e1, lam] + e1/4]",
  FrobIntReduce[lam (lam - 1) FrobIntD[FrobIntD[e1, lam], lam] + (2 lam - 1) FrobIntD[e1, lam] + e1/4]];

Print["--- 3. local series\n"];
show["FrobIntSeries[{0, 1}, {t, 0, 1}, 2]            (-Li2(t) at t = 1; shown with u = 1 - t)", nice[FrobIntSeries[{0, 1}, {t, 0, 1}, 2] /. t -> 1 - u]];
p = (1 - t^2) (1 - t^2/3);
show["FrobIntSeries[{sqrt[p]}, {t, 0, 1}, 2]         (elliptic integral at its branch point; u = 1 - t)", nice[FrobIntSeries[{sqrt[p]}, {t, 0, 1}, 2] /. t -> 1 - u]];
show["FrobIntSeries[{1, 0}, {t, 0}, 2]               (around the base point)", nice[FrobIntSeries[{1, 0}, {t, 0}, 2]]];

Print["--- 4. constants\n"];
show["FrobIntRecognize[FrobInt[{0, 0, 1, -1}, {t, 0, 1}], FrobIntConstants[4], \"Digits\" -> 80]",
  FrobIntRecognize[FrobInt[{0, 0, 1, -1}, {t, 0, 1}], FrobIntConstants[4], "Digits" -> 80]];
show["FrobIntRecognize[FrobInt[{nsqrt[t^2, p]}, {t, 0, 1}], {EllipticK[1/3], EllipticE[1/3]}]",
  FrobIntRecognize[FrobInt[{nsqrt[t^2, p]}, {t, 0, 1}], {EllipticK[1/3], EllipticE[1/3]}]["closedForm"]];
FrobIntQuit[];
