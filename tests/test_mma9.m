(* cases found by the seal tests: kept here as permanent tests *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Quiet[Abs[val - ref]]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 70], " diff ", ToString[N[d, 3], InputForm]]];
yes[name_, cond_] := (ntest++; If[!TrueQ[cond], nfail++];
  Print[If[TrueQ[cond], "ok   ", "FAIL "], name]);
q = t (t + 1) (t + 4) (t + 9); p2 = t (t + 4); c3 = (t + 1) (t + 2) (t + 3);

(* 1. the series around a base point that is a branch point (the engine stopped with an error) *)
near0[name_, w_] := check[name, FrobIntSeries[w, {t, 0}, 4, "Digits" -> 30] /. t -> 1/200, FrobInt[w, {t, 0, 1/200}], 10^-9];
near0["series at a base point that is a branch point", {sqrt[p2], sqrt[c3]}];
near0["the same with a power t^(-2/3)", {-1, ker[t^(-2/3) (1 - t)^(1/5)]}];
near0["the same with an elliptic letter and a pole", {sqrt[p2], 0, nsqrt[t, q]}];
near0["the same with K(t) as kernel", {sqrt[p2], sqrt[c3], ker[(t + 2)^(1/3)/(t + 3)], ker[EllipticK[t]]}];

(* 2. a one-form that vanishes on a piece of the path (the engine stopped with an error) *)
p0 = {1/3, 1/4}; p1 = {2/3, 3/4};
w2 = {dlog[x], dlog[2 + x], dlog[1 - x]};
one = FrobInt[{0, -2, 1}, {t, 1/3, 2/3}];
check["letters in x only, path x then y", FrobInt[w2, {{x, y}, p0, {2/3, 1/4}, p1}], one, 10^-26];
check["letters in x only, path y then x", FrobInt[w2, {{x, y}, p0, {1/3, 3/4}, p1}], one, 10^-26];
check["a mixed word with a letter that vanishes on one line",
  FrobInt[{dlog[1 - x y], dlog[1 - x y], dlog[1 + Sqrt[1 + x y]], dlog[2 + x y]}, {{x, y}, p0, {2/3, 1/4}, p1}],
  FrobInt[{dlog[1 - t], dlog[1 - t], dlog[1 + Sqrt[1 + t]], dlog[2 + t]}, {t, 1/12, 1/2}], 10^-26];
check["all letters vanish on the first line", FrobInt[{dlog[y], dlog[1 + y]}, {{x, y}, p0, {2/3, 1/4}, p1}],
  FrobInt[{0, -1}, {t, 1/4, 3/4}], 10^-26];

(* 3. regularised values and the shuffle product *)
a3 = FrobInt[{-1}, {t, 1/5, Infinity}]; b3 = FrobInt[{sqrt[c3]}, {t, 1/5, Infinity}];
check["shuffle at infinity with a logarithmic divergence", a3 b3,
  FrobInt[{-1, sqrt[c3]}, {t, 1/5, Infinity}] + FrobInt[{sqrt[c3], -1}, {t, 1/5, Infinity}], 10^-26];
k3 = ker[t^2/((t + 3) Sqrt[c3])];          (* grows like t^(-1/2): a divergence like a power *)
yes["with a divergence like a power the finite parts do not multiply (documented)",
  Abs[FrobInt[{k3}, {t, 1/5, Infinity}]^2 - 2 FrobInt[{k3, k3}, {t, 1/5, Infinity}]] > 10^-3];
(* a word that FrobIntReduce leaves as it is does not take part in the shuffle step *)
obj = FrobInt[{comb[0, q]}, {t, 0, x}];           (* a pole at the branch point that is the base point *)
yes["a word that is left as it is", Quiet[FrobIntReduce[obj]] === obj];
yes["it is not multiplied out by the shuffle product", Quiet[FrobIntReduce[obj FrobInt[{-1}, {t, 0, x}]]] === obj FrobInt[{-1}, {t, 0, x}]];
obj2 = FrobInt[{comb[0, q], -1}, {t, 0, x}];      (* here the word converges and is reduced *)
check["a convergent word with such a letter is reduced, same value",
  FrobIntN[FrobIntReduce[obj2], x -> 1/2, "Digits" -> 40], FrobIntN[obj2, x -> 1/2, "Digits" -> 40], 10^-36];
yes["and it has basis letters only", FreeQ[FrobIntReduce[obj2], comb[0, _]]];

FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
