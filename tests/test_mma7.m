(* normal form of words with square roots (FrobIntReduce) and derivatives with respect to
   parameters (FrobIntD) *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Abs[val - ref]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 70], " diff ", ToString[N[d, 3], InputForm]]];
yes[name_, cond_] := (ntest++; If[!TrueQ[cond], nfail++];
  Print[If[TrueQ[cond], "ok   ", "FAIL "], name]);
q = t (t + 1) (t + 4) (t + 9); p2 = t (t + 4); s6 = (t^2 + 1) (t^2 + 4) (t^2 + 9);

(* 1. reduction of kernels: kernel = Sum c_i letter_i + d(primitive)/dt, exactly *)
kernels = {ker[1/((t + 1) (t + 2)^2)], ker[(t^5 + 1)/((t - 3)^3 (t^2 + 1))], nsqrt[t^4, q], nsqrt[t^7, q],
   ker[1/((t - 2)^2 Sqrt[q])], comb[0, q], ker[1/(t^3 Sqrt[q])], ncomb[-1, t^2, q], nsqrt[t^3, p2],
   ker[Sqrt[p2]/(t - 1)^2], ker[1/Sqrt[t + 3]], ker[t^2/((t - 1) Sqrt[t + 3])], nsqrt[t^6, s6],
   ker[(1 + Sqrt[t + 1])/(t + 3 + Sqrt[t + 1] Sqrt[t + 2])], ker[1/((t - y) (t - 2 y)^2 Sqrt[t (t + 1) (t + y)])],
   dlog[(t + 2 - Sqrt[p2])/(t + 2 + Sqrt[p2])], ker[(t^2 + 1)/(Sqrt[t + 1] Sqrt[q] (t - 5)^2)]};
Do[Module[{r = FrobIntKernelReduce[k, t], rhs, d},
    rhs = Total[#[[1]] FrobIntKernel[#[[2]], t] & /@ r["letters"]] + D[r["primitive"], t];
    (* A zero residual needs an absolute accuracy goal. *)
    d = (FrobIntKernel[k, t] - rhs) /. {t -> 37/100 + I/7, y -> 11/13};
    check["kernel reduction " <> StringTake[ToString[k, InputForm], UpTo[50]], N[d, {40, 40}], 0, 10^-30]],
  {k, kernels}];
yes["no third-kind letter at a branch point", FreeQ[FrobIntKernelReduce[comb[0, q], t]["letters"], comb]];
yes["a root of a linear polynomial alone is a derivative", FrobIntKernelReduce[ker[1/Sqrt[t + 3]], t]["letters"] === {}];

(* 2. words: the normal form has the same value *)
same[name_, obj_, rules_, tol_ : 10^-36] := Module[{nf = FrobIntReduce[obj]},
  check[name, FrobIntN[nf, rules, "Digits" -> 40], FrobIntN[obj, rules, "Digits" -> 40], tol]];
same["weight 1, regular base", FrobInt[{nsqrt[t^4, q]}, {t, 1, x}], x -> 3];
same["weight 2", FrobInt[{nsqrt[t^3, q], ker[1/((t - 5)^2 Sqrt[q])]}, {t, 1, x}], x -> 3];
same["weight 3, rational and elliptic", FrobInt[{ker[t/(t + 2)^2], nsqrt[t^4, q], comb[0, q]}, {t, 1, x}], x -> 3];
same["weight 3, first letter a derivative", FrobInt[{ker[1/(t + 2)^2], -1, sqrt[q]}, {t, 1, x}], x -> 3];
same["weight 4", FrobInt[{nsqrt[t^3, q], -1, ker[1/(t + 2)^2], nsqrt[t^5, q]}, {t, 1, x}], x -> 3];
same["two radicands", FrobInt[{ker[(1 + Sqrt[t + 1])/(t + 3 + Sqrt[t + 1] Sqrt[t + 2])], nsqrt[t^2, p2]}, {t, 1, x}], x -> 3];
same["dlog letter", FrobInt[{dlog[(t + 2 - Sqrt[p2])/(t + 2 + Sqrt[p2])], -1, nsqrt[t^3, p2]}, {t, 1/3, x}], x -> 2];
same["base at a singular point", FrobInt[{0, nsqrt[t^2, p2]}, {t, 0, x}], x -> 1/2];
same["base at a singular point, weight 3", FrobInt[{nsqrt[t^3, q], 0, -1}, {t, 0, x}], x -> 1/2];
same["base at a singular point, trailing zero", FrobInt[{ker[t/(t + 2)^2], nsqrt[t^3, q], 0}, {t, 0, x}], x -> 1/2];
same["complex end point", FrobInt[{nsqrt[t^3, q], ker[1/(t + 2)^2]}, {t, 1, x}], x -> 2 + I];
same["a path through a point", FrobInt[{nsqrt[t^3, q], comb[-2, q]}, {t, 1, 1 + I, x}], x -> 3];
same["past a branch point (continued root)", FrobInt[{nsqrt[t^2, (1 - t) (t + 2)], -3}, {t, 0, x}], x -> 2];
same["past a branch point, above", FrobInt[{nsqrt[t^2, (1 - t) (t + 2)], -3}, {t, 0, x}, "Bow" -> "Above"], x -> 2];
same["parameters in the letters", FrobInt[{ker[1/(t - y)^2], comb[2 y, t (t + 1) (t + y)], nsqrt[t^3, t (t + 1) (t + y)]}, {t, 1, x}],
  {x -> 3, y -> 5/7}];
same["genus two", FrobInt[{nsqrt[t^6, s6], comb[1, s6], ker[1/((t - 1)^2 Sqrt[s6])]}, {t, 0, x}], x -> 1/2];
yes["the principal root would be wrong past the branch point",
  Abs[FrobIntN[FrobIntRoot[(1 - t) (t + 2), {t, 0, x}, "Bow" -> "Above"], x -> 2] - Sqrt[(1 - 2) (2 + 2)]] > 1];

(* 3. the normal form is unique: equal functions give equal expressions *)
zero[name_, e_] := yes[name, FrobIntReduce[e] === 0];
zero["partial fractions", FrobInt[{ker[1/((t + 1) (t + 2))], 0}, {t, 0, x}] - FrobInt[{-1, 0}, {t, 0, x}] + FrobInt[{-2, 0}, {t, 0, x}]];
zero["dlog of a quotient", FrobInt[{dlog[(t + 1)/(t + 2)], sqrt[q]}, {t, 1, x}] - FrobInt[{-1, sqrt[q]}, {t, 1, x}] + FrobInt[{-2, sqrt[q]}, {t, 1, x}]];
zero["shuffle product", FrobInt[{sqrt[q]}, {t, 1, x}] FrobInt[{comb[-2, q], nsqrt[t, q]}, {t, 1, x}] -
   (FrobInt[{sqrt[q], comb[-2, q], nsqrt[t, q]}, {t, 1, x}] + FrobInt[{comb[-2, q], sqrt[q], nsqrt[t, q]}, {t, 1, x}] +
    FrobInt[{comb[-2, q], nsqrt[t, q], sqrt[q]}, {t, 1, x}])];
zero["two ways of writing a root", FrobInt[{ker[Sqrt[q]/(t (t + 1) (t + 4) (t + 9))], -1}, {t, 1, x}] - FrobInt[{sqrt[q], -1}, {t, 1, x}]];
zero["a constant in the radicand", FrobInt[{sqrt[4 q], 0}, {t, 1, x}] - FrobInt[{sqrt[q], 0}, {t, 1, x}]/2];
zero["partial integration", FrobInt[{ker[D[t^2 Sqrt[p2], t]], -1}, {t, 1, x}] -
   (x^2 FrobIntRoot[p2, {t, 1, x}] FrobInt[{-1}, {t, 1, x}] - FrobInt[{ker[t^2 Sqrt[p2]/(t + 1)]}, {t, 1, x}])];
zero["derivative in the end point, two ways", FrobIntD[FrobInt[{nsqrt[t^3, q], -1}, {t, 1, x}], x] - D[FrobInt[{nsqrt[t^3, q], -1}, {t, 1, x}], x]];
w3 = FrobInt[{nsqrt[t^3, q], ker[1/(t + 2)^2], comb[0, q]}, {t, 1, x}];
yes["the reduction is idempotent", FrobIntReduce[FrobIntReduce[w3]] === FrobIntReduce[w3]];
yes["a reduced word has basis letters only",
  FreeQ[FrobIntReduce[w3], ker] && FreeQ[FrobIntReduce[w3] /. nsqrt[t^m_., _] /; m <= 2 :> 0, nsqrt]];
yes["letters outside the class: left as it is", Quiet[FrobIntReduce[FrobInt[{ker[EllipticK[t]], 0}, {t, 0, x}]]] === FrobInt[{ker[EllipticK[t]], 0}, {t, 0, x}]];

(* 4. derivatives with respect to a parameter *)
g1 = FrobInt[{0, 1/y}, {t, 0, x}];                                 (* -Li2(x y) *)
yes["d/dy G(0, 1/y; x) = G(1/y; x)/y after reduction", Simplify[FrobIntReduce[FrobIntD[g1, y]] - FrobInt[{1/y}, {t, 0, x}]/y] === 0];
check["d/dy G(0, 1/y; x), value", FrobIntN[FrobIntD[g1, y], {x -> 1/2, y -> 1/3}, "Digits" -> 40], Log[1 - 1/6]/(1/3), 10^-36];
wa = FrobInt[{sqrt[t (t + 1) (t + a)], -1/2, nsqrt[t, t (t + 1) (t + a)]}, {t, 1, x}];
h = 10^-20;
dq[f_, v_, v0_, rest_] := (FrobIntN[f, Join[{v -> v0 + h}, rest], "Digits" -> 80] - FrobIntN[f, Join[{v -> v0 - h}, rest], "Digits" -> 80])/(2 h);
check["parameter in a radicand: d/da against a difference quotient", FrobIntN[FrobIntD[wa, a], {a -> 3, x -> 2}, "Digits" -> 60], dq[wa, a, 3, {x -> 2}], 10^-36];
check["the same after reduction", FrobIntN[FrobIntReduce[FrobIntD[wa, a]], {a -> 3, x -> 2}, "Digits" -> 60], dq[wa, a, 3, {x -> 2}], 10^-36];
wb = FrobInt[{comb[y, p2], 1/y, sqrt[p2]}, {t, y^2, 1 + y}];
check["end point, base point and letters depend on y", FrobIntN[FrobIntD[wb, y], {y -> 3/2}, "Digits" -> 60], dq[wb, y, 3/2, {}], 10^-36];
check["derivative of a continued root", FrobIntN[FrobIntD[FrobIntRoot[(1 - t) (t + a), {t, 0, x}], a], {a -> 2, x -> 2}, "Digits" -> 40],
  dq[FrobIntRoot[(1 - t) (t + a), {t, 0, x}], a, 2, {x -> 2}], 10^-36];
(* the Picard-Fuchs equation of the elliptic integral of the first kind: the operator applied to
   I(dt/y; 0 -> x), y^2 = t (t - 1) (t - lam), leaves an algebraic function *)
e1 = FrobInt[{sqrt[t (t - 1) (t - lam)]}, {t, 0, x}];
pf = FrobIntReduce[lam (lam - 1) FrobIntD[FrobIntD[e1, lam], lam] + (2 lam - 1) FrobIntD[e1, lam] + e1/4];
yes["Picard-Fuchs: no integral is left", FreeQ[pf, FrobInt]];
check["Picard-Fuchs: the algebraic remainder", FrobIntN[pf, {lam -> -2, x -> 1/2}, "Digits" -> 40],
  With[{l = -2, xx = 1/2}, -Sqrt[xx (xx - 1) (xx - l)]/(2 (xx - l)^2)], 10^-36];

(* 5. names that a user types must not meet a name inside the package *)
Clear[q, h];        (* used above with values *)
Do[With[{v = v},
    check["path variable named " <> ToString[v], FrobInt[{sqrt[(v + 2) (v + 5)], -1, 0}, {v, 1/2, 2}],
      FrobInt[{sqrt[(t + 2) (t + 5)], -1, 0}, {t, 1/2, 2}], 10^-28]],
  {v, {k, a, q, w, i, n, e, g, f, p, r, s, c, d, h, m, b, l, j, z, u}}];
check["path variables named k and q", FrobInt[{dlog[k q], dlog[1 - k q]}, {{k, q}, {0, 0}, {2/3, 3/4}}], -PolyLog[2, 1/2], 10^-28];
check["special function, path variable named a", FrobInt[{ker[EllipticK[a]], -1}, {a, 0, 1/2}],
  FrobInt[{ker[EllipticK[t]], -1}, {t, 0, 1/2}], 10^-28];
check["algebraic function named g, path variable named k",
  FrobInt[{ker[1/(k + 2 + g)], 0}, {k, 1/2, 2}, "Algebraic" -> {g -> {g^3 + k g + 1, -0.7}}],
  FrobInt[{ker[1/(t + 2 + u)], 0}, {t, 1/2, 2}, "Algebraic" -> {u -> {u^3 + t u + 1, -0.7}}], 10^-28];
ref5 = FrobIntN[FrobIntReduce[FrobInt[{ker[1/(t - y)^2], comb[2 y, t (t + 1) (t + y)], nsqrt[t^3, t (t + 1) (t + y)]}, {t, 1, x}]],
   {x -> 3, y -> 5/7}, "Digits" -> 40];
Do[With[{v = v},
    check["reduction with a parameter named " <> ToString[v],
      FrobIntN[FrobIntReduce[FrobInt[{ker[1/(t - v)^2], comb[2 v, t (t + 1) (t + v)], nsqrt[t^3, t (t + 1) (t + v)]}, {t, 1, x}]],
        {x -> 3, v -> 5/7}, "Digits" -> 40], ref5, 10^-36]],
  {v, {a, k, m, i, n, f, g, p, q, h, d, c, b, r, s, e}}];
Do[With[{v = v},
    check["reduction with the path variable named " <> ToString[v],
      FrobIntN[FrobIntReduce[FrobInt[{ker[1/(v - y)^2], comb[2 y, v (v + 1) (v + y)], nsqrt[v^3, v (v + 1) (v + y)]}, {v, 1, x}]],
        {x -> 3, y -> 5/7}, "Digits" -> 40], ref5, 10^-36]],
  {v, {a, k, m, i, f, g, p, q}}];
check["derivative with respect to a parameter named k",
  FrobIntN[FrobIntReduce[FrobIntD[FrobInt[{0, 1/k}, {t, 0, x}], k]], {x -> 1/2, k -> 1/3}, "Digits" -> 40], Log[1 - 1/6]/(1/3), 10^-36];
check["system, path variable named k",
  Norm[Flatten[FrobIntSystem[{{{1, 2}, {0, -1}}, {{0, 1}, {3, 1}}}, {-1, sqrt[(k + 2) (k + 5)]}, {2, 5}, {k, 1/2, 2}, "Order" -> 2] -
     FrobIntSystem[{{{1, 2}, {0, -1}}, {{0, 1}, {3, 1}}}, {-1, sqrt[(t + 2) (t + 5)]}, {2, 5}, {t, 1/2, 2}, "Order" -> 2]]], 0, 10^-26];
A0k = {{0, 1}, {1/(4 k (1 - k)), -(1 - 2 k)/(k (1 - k))}}; A1k = {{1/(k + 1), 0}, {0, 1/(k + 2)}};
A0t = A0k /. k -> t; A1t = A1k /. k -> t;
check["FrobIntSolve, path variable named k, expansion variable named e",
  Norm[Flatten[FrobIntSolve[A0k + e A1k, e, {1, 0}, {k, 1/4, 2/3}, "Order" -> 2] -
     FrobIntSolve[A0t + eps A1t, eps, {1, 0}, {t, 1/4, 2/3}, "Order" -> 2]]], 0, 10^-24];

FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
