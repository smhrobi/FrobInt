(* symbolic results: FrobInt objects with symbols, substitution, FrobIntN, derivatives *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Abs[val - ref]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 66], " diff ", ScientificForm[N[d, 3]]]];
yes[name_, cond_] := (ntest++; If[!TrueQ[cond], nfail++];
  Print[If[TrueQ[cond], "ok   ", "FAIL "], name]);
p1 = (t + 2) (t + 5);

(* 1. objects with symbols are not evaluated *)
f1 = FrobInt[{0, 1}, {t, 0, x}];
yes["a symbolic end point: not evaluated", Head[f1] === FrobInt];
yes["a symbol in a letter: not evaluated", Head[FrobInt[{0, 1/y}, {t, 0, 1/2}]] === FrobInt];
yes["a symbol in a radicand: not evaluated", Head[FrobInt[{sqrt[(t + a) (t + 5)], -1}, {t, 0, 1/2}]] === FrobInt];
yes["several variables, symbolic end point: not evaluated",
  Head[FrobInt[{dlog[x y], dlog[1 - x y]}, {{x, y}, {0, 0}, {x1, y1}}]] === FrobInt];
yes["the empty word is 1", FrobInt[{}, {t, 0, x}] === 1];

(* 2. numbers for the symbols *)
check["end point", f1 /. x -> 1/2, -PolyLog[2, 1/2], 10^-28];
check["letter with a parameter: G(0, 1/y; x) = -Li2(x y)", FrobInt[{0, 1/y}, {t, 0, x}] /. {x -> 1/2, y -> 1/3},
  -PolyLog[2, 1/6], 10^-28];
check["parameter in a radicand", FrobInt[{sqrt[(t + a) (t + 5)], -1}, {t, 1/2, x}] /. {a -> 2, x -> 2},
  FrobInt[{sqrt[p1], -1}, {t, 1/2, 2}], 10^-28];
check["several variables", FrobInt[{dlog[x y], dlog[1 - x y]}, {{x, y}, {0, 0}, {x1, y1}}] /. {x1 -> 2/3, y1 -> 3/4},
  -PolyLog[2, 1/2], 10^-28];
check["an option written in the object", FrobInt[{1}, {t, 0, x}, "Bow" -> "Above"] /. x -> 2, -I Pi, 10^-28];

(* 3. FrobIntN *)
res = -FrobInt[{0, 1}, {t, 0, x}] - FrobInt[{0, 1}, {t, 0, 1 - x}] +
   FrobInt[{0}, {t, 0, x}] FrobInt[{1}, {t, 0, x}] - Pi^2/6;        (* reflection of Li2: zero *)
check["FrobIntN: reflection formula of Li2, 60 digits", FrobIntN[res, {x -> 1/3}, "Digits" -> 60], 0, 10^-57];
res2 = Pi^2/6 FrobInt[{0, 1/y}, {t, 0, x}] + 2 FrobInt[{sqrt[t (t + 4)], -1}, {t, 0, x}]^2 -
   y FrobInt[{sqrt[t (t + 4)], -1, 0}, {t, 0, x}];
ref2 = Pi^2/6 FrobInt[{0, 3}, {t, 0, 9/10}, "Digits" -> 100] +
   2 FrobInt[{sqrt[t (t + 4)], -1}, {t, 0, 9/10}, "Digits" -> 100]^2 -
   1/3 FrobInt[{sqrt[t (t + 4)], -1, 0}, {t, 0, 9/10}, "Digits" -> 100];
v2 = FrobIntN[res2, {x -> 9/10, y -> 1/3}, "Digits" -> 100];
check["FrobIntN: a combination with roots, 100 digits", v2, ref2, 10^-97];
yes["FrobIntN returns the digits asked for", Precision[v2] >= 99];
check["FrobIntN keeps an option of the object", FrobIntN[FrobInt[{1}, {t, 0, x}, "Bow" -> "Above"] + 1, x -> 2], 1 - I Pi, 10^-28];
check["FrobIntN: an option given to FrobIntN", FrobIntN[FrobInt[{1}, {t, 0, x}], x -> 2, "Bow" -> "Above"], -I Pi, 10^-28];
yes["FrobIntN leaves what is still symbolic", !FreeQ[FrobIntN[f1 + FrobInt[{0, 1}, {t, 0, 1/2}], {}], FrobInt]];

(* 4. derivatives *)
w = {sqrt[1 + t^2], -1, 0, sqrt[p1]};
obj = FrobInt[w, {t, 1/2, x}];
yes["d/dx: the first letter comes out", D[obj, x] === FrobInt[Rest[w], {t, 1/2, x}]/FrobIntRoot[1 + t^2, {t, 1/2, x}]];
h = 10^-20;
num = (FrobInt[w, {t, 1/2, 2 + h}, "Digits" -> 80] - FrobInt[w, {t, 1/2, 2 - h}, "Digits" -> 80])/(2 h);
check["d/dx against a difference quotient", FrobIntN[D[obj, x], x -> 2, "Digits" -> 60], num, 10^-36];
objb = FrobInt[w, {t, t0, 2}];
numb = (FrobInt[w, {t, 1/2 + h, 2}, "Digits" -> 80] - FrobInt[w, {t, 1/2 - h, 2}, "Digits" -> 80])/(2 h);
check["d/dt0 against a difference quotient", FrobIntN[D[objb, t0], t0 -> 1/2, "Digits" -> 60], numb, 10^-36];
yes["second derivative", FreeQ[D[obj, {x, 2}], Derivative]];
check["d/dx of the reflection formula vanishes", FrobIntN[D[res, x], x -> 1/3, "Digits" -> 40], 0, 10^-37];
(* a differential equation: g = {I(-1; x), I(0, -1; x)} solves g' = {{0, 0}, {1/x, 0}} g + {1/(x + 1), 0} *)
g2 = FrobInt[{0, -1}, {t, 0, x}];
yes["a word satisfies its differential equation", Simplify[D[g2, x] - FrobInt[{-1}, {t, 0, x}]/x] === 0];

FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
