(* FrobInt: every form of the syntax, with a known value next to each result where one exists.
   Run:  math -script syntax.m *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
num[v_] := ToString[NumberForm[N[v, 25], 25]];
dif[d_] := If[d == 0, "below 10^-" <> ToString[Floor[Accuracy[d]]], "10^" <> ToString[Round[Log10[d]]]];
nums[l_, d_] := Map[ToString[NumberForm[N[#, d], d]] &, l, {-1}];
ms[x_] := ToString[NumberForm[1000. x, {6, 1}]];
show[name_, val_] := Print[StringPadRight[name, 46], num[val]];
show[name_, val_, ref_] := Print[StringPadRight[name, 46], num[val], "   (known value: difference ",
   dif[Abs[val - ref]], ")"];

Print["--- 1. a word and a path: FrobInt[{w1, ..., wn}, {t, t0, t1}]"];
(* a number a is the letter dt/(t - a): these words are the GPLs, G(a1,...,an; x) = FrobInt[{a1,...,an}, {t, 0, x}] *)
show["G(1; 1/2) = Log[1/2]", FrobInt[{1}, {t, 0, 1/2}], Log[1/2]];
show["G(0, 1; 1/2) = -Li2(1/2)", FrobInt[{0, 1}, {t, 0, 1/2}], -PolyLog[2, 1/2]];
show["G(0, 0, 1; 1/2) = -Li3(1/2)", FrobInt[{0, 0, 1}, {t, 0, 1/2}], -PolyLog[3, 1/2]];
show["the same, 60 digits", FrobInt[{0, 0, 1}, {t, 0, 1/2}, "Digits" -> 60], -PolyLog[3, 1/2]];
(* weight 8: G(-1/3, 1, 0, -1/5, 2, -1, 0, -1/2; 9/10) *)
w8 = {-1/3, 1, 0, -1/5, 2, -1, 0, -1/2};
show["weight 8, 30 digits", FrobInt[w8, {t, 0, 9/10}]];
Print["   time per call: ", ms[First[AbsoluteTiming[Do[FrobInt[w8, {t, 0, 9/10}], {10}]]]/10], " ms (30 digits), ",
  ms[First[AbsoluteTiming[FrobInt[w8, {t, 0, 9/10}, "Digits" -> 100]]]], " ms (100 digits)"];

Print["--- 2. letters with square roots"];
p = (1 - t^2) (1 - t^2/3);
show["sqrt[p]:  Int dt/Sqrt[p] = K(1/3)", FrobInt[{sqrt[p]}, {t, 0, 1}], EllipticK[1/3]];
show["comb[a, p]:  dt/((t - a) Sqrt[p])", FrobInt[{comb[-1, t]}, {t, 0, Infinity}], Pi];
show["nsqrt[q, p]:  q dt/Sqrt[p]", FrobInt[{nsqrt[t, 1 + t^2]}, {t, 0, 1}], Sqrt[2] - 1];
show["ncomb[a, q, p]:  q dt/((t - a) Sqrt[p])", FrobInt[{ncomb[-2, t, 1 + t^2]}, {t, 0, 1}],
  NIntegrate[s/((s + 2) Sqrt[1 + s^2]), {s, 0, 1}, WorkingPrecision -> 40]];
q = t (t + 1) (t + 4) (t + 9);       (* an elliptic curve y^2 = q: letters of the first, third and second kind *)
show["three elliptic letters, weight 3", FrobInt[{sqrt[q], comb[-2, q], nsqrt[t, q]}, {t, 0, 1/2}]];
show["three equal letters = F^3/6", FrobInt[{sqrt[p], sqrt[p], sqrt[p]}, {t, 0, 1/2}], EllipticF[ArcSin[1/2], 1/3]^3/6];
show["a word of weight 4 with two roots", FrobInt[{sqrt[(t + 2) (t + 5)], -1, 0, sqrt[(t + 3) (t + 7)]}, {t, 1/2, 2}]];

Print["--- 3. any kernel: ker[f] is f(t) dt, dlog[f] is d log f"];
show["ker[t^(-2/3) (1-t)^(1/5)] = Beta[1/3, 6/5]", FrobInt[{ker[t^(-2/3) (1 - t)^(1/5)]}, {t, 0, 1}], Beta[1/3, 6/5]];
show["complex power", FrobInt[{ker[(1 + t^2)^(1/5 + I/3)/(t + 3)]}, {t, 1/3, 2}],
  NIntegrate[(1 + s^2)^(1/5 + I/3)/(s + 3), {s, 1/3, 2}, WorkingPrecision -> 40]];
show["ker[EllipticK[t]]", FrobInt[{ker[EllipticK[t]]}, {t, 0, 1/2}],
  NIntegrate[EllipticK[s], {s, 0, 1/2}, WorkingPrecision -> 40]];
show["quotient: ker[1/(1 + EllipticK[t])]", FrobInt[{ker[1/(1 + EllipticK[t])]}, {t, 1/4, 2/3}],
  NIntegrate[1/(1 + EllipticK[s]), {s, 1/4, 2/3}, WorkingPrecision -> 40]];
show["dlog[1 + Sqrt[1 + t]]", FrobInt[{dlog[1 + Sqrt[1 + t]]}, {t, 0, 3}], Log[3/2]];
show["mixed: {ker[BesselJ[0,t]], -1, sqrt[1+t^2]}", FrobInt[{ker[BesselJ[0, t]], -1, sqrt[1 + t^2]}, {t, 0, 2}]];

Print["--- 4. algebraic functions: option \"Algebraic\" -> {u -> {P(t, u), value near the base point}}"];
show["u^3 + t u + 1 = 0, root near -0.7", FrobInt[{ker[1/(t + 2 + u)], 0}, {t, 1/2, 2},
  "Algebraic" -> {u -> {u^3 + t u + 1, -0.7}}]];

Print["--- 5. paths"];
show["{t, t0, w1, t1}: through the point w1", Chop[FrobInt[{0, 1}, {t, 0, (1 + I)/4, 1/2}], 10^-28], -PolyLog[2, 1/2]];
show["end at Infinity", FrobInt[{sqrt[(t + 1) (t + 2) (t + 3)]}, {t, 0, Infinity}], 2 CarlsonRF[1, 2, 3]];
show["pole on the path, \"Bow\" -> \"Below\"", FrobInt[{1}, {t, 0, 2}], I Pi];
show["pole on the path, \"Bow\" -> \"Above\"", FrobInt[{1}, {t, 0, 2}, "Bow" -> "Above"], -I Pi];
show["\"AllPoints\" -> True: last of 3 values", Last[FrobInt[{0, 1}, {t, 0, 1/4, 1/2}, "AllPoints" -> True]], -PolyLog[2, 1/2]];

Print["--- 6. several variables: letters are one-forms, the path is a chain of straight lines"];
show["{dlog[x y], dlog[1 - x y]} = -Li2(xy)", FrobInt[{dlog[x y], dlog[1 - x y]}, {{x, y}, {0, 0}, {2/3, 3/4}}], -PolyLog[2, 1/2]];
show["the same along another path", FrobInt[{dlog[x y], dlog[1 - x y]}, {{x, y}, {0, 0}, {1/5, 1/2}, {2/3, 3/4}}], -PolyLog[2, 1/2]];
show["form[{fx, fy}] = fx dx + fy dy", FrobInt[{form[{y, x}]}, {{x, y}, {0, 0}, {2, 3}}], 6];

Print["--- 7. several words at once (shared inner parts are computed once)"];
Print[nums[FrobInt[{{0, 1}, {0, 0, 1}, {1, 0, 1}}, {t, 0, 1/2}], 20]];

Print["--- 8. systems"];
(* dg = eps (M1 dlog(t+1) + M2 dt/Sqrt[(t+2)(t+5)]) g,  g = Sum eps^k g_k,  g = g0 at the base point *)
Print[nums[FrobIntSystem[{{{1, 2}, {0, -1}}, {{0, 1}, {3, 1}}}, {-1, sqrt[(t + 2) (t + 5)]}, {2, 5},
   {t, 1/2, 2}, "Order" -> 2], 15]];
(* dg = (A0 + eps A1) g with any rational A0: here the equation of K(t) and E(t) at eps = 0 *)
A0 = {{0, 1}, {1/(4 t (1 - t)), -(1 - 2 t)/(t (1 - t))}}; A1 = {{1/(t + 1), 0}, {0, 1/(t + 2)}};
Print[nums[FrobIntSolve[A0 + eps A1, eps, {1, 0}, {t, 1/4, 2/3}, "Order" -> 2], 15]];

Print["--- 9. symbolic results: with symbols inside, FrobInt[...] is not evaluated"];
res = Pi^2/6 FrobInt[{0, 1/y}, {t, 0, x}] + 2 FrobInt[{sqrt[t (t + 4)], -1}, {t, 0, x}]^2;
Print["res = ", ToString[res, InputForm]];
show["res /. {x -> 9/10, y -> 1/3}", res /. {x -> 9/10, y -> 1/3}];
Print["FrobIntN[res, {x -> 9/10, y -> 1/3}, \"Digits\" -> 50] = ",
  ToString[NumberForm[FrobIntN[res, {x -> 9/10, y -> 1/3}, "Digits" -> 50], 50]]];
Print["D[res, x] = ", ToString[D[res, x], InputForm]];

Print["--- 10. tools"];
Print["FrobIntInfo[]:  ", Map[If[Head[#] === Real, ToString[NumberForm[#, 3]], #] &, FrobIntInfo[]]];
Print["FrobIntKernel[comb[-1, t], t]:  ", FrobIntKernel[comb[-1, t], t]];
Print["FrobIntRecognize:  ", FrobIntRecognize[FrobInt[{0, 1}, {t, 0, 1/2}, "Digits" -> 40], {Pi^2, Log[2]^2}]];
FrobIntQuit[];
