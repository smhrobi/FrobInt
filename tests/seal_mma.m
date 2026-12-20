(* Seal test of the interface: random words of several weights over all kinds of letters, at regular
   points, poles, branch points and infinity.
     A  values against a direct numerical solution of the nested integral (independent of the engine)
     B  normal form: same value; derivative of the normal form = normal form of the derivative
     C  derivatives with respect to a parameter against difference quotients
     D  local series against the function near the point
     E  several variables: two paths
     F  constants at special points
   usage: math -script seal_mma.m          (the number of cases per group is NC below) *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
NC = 30; SeedRandom[20261214];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d},
  d = Quiet[Abs[val - ref]/Max[1, Abs[ref]]];
  ntest++; If[!TrueQ[d < tol], nfail++;
    Print["FAIL ", name, "   ", ToString[N[val, 12], InputForm], "   ", ToString[N[ref, 12], InputForm]]]];
yes[name_, cond_] := (ntest++; If[!TrueQ[cond], nfail++; Print["FAIL ", name]]);
q = t (t + 1) (t + 4) (t + 9); p2 = t (t + 4); c3 = (t + 1) (t + 2) (t + 3); s6 = (t^2 + 1) (t^2 + 4) (t^2 + 9);
b5 = (1 - t) (t + 3);
rat = {0, 1, -1, 2, -1/3, 1/2, -3};
rootsB = {sqrt[q], sqrt[p2], sqrt[c3], sqrt[s6], sqrt[b5], comb[-1/3, q], comb[2, c3], comb[-2, p2], nsqrt[t, q],
   nsqrt[t^2, q], nsqrt[t, c3], nsqrt[t^3, s6], comb[1/2, s6]};
rootsN = {nsqrt[t^4, q], nsqrt[t^3, p2], ker[1/((t + 2)^2 Sqrt[c3])], ker[t/(t + 2)^2], ker[1/((t - 5)^2 Sqrt[q])],
   ker[(1 + Sqrt[t + 1])/(t + 3 + Sqrt[t + 1] Sqrt[t + 2])], dlog[(t + 2 - Sqrt[p2])/(t + 2 + Sqrt[p2])],
   ker[Sqrt[p2]/(t + 1)^2], ncomb[-1, t^2, c3], ker[1/(Sqrt[t + 2] Sqrt[c3])]};
other = {ker[t^(-2/3) (1 - t)^(1/5)], ker[(t + 2)^(1/3)/(t + 3)], ker[(t + 2)^(1/5 + I/3)], ker[EllipticK[t]],
   ker[1/(1 + EllipticK[t])], ker[BesselJ[0, t]], ker[Hypergeometric2F1[1/3, 1/2, 5/4, t]], dlog[1 + EllipticE[t]],
   ker[1/(1 + (1 + t)^(1/3) + t Sqrt[2 + t])]};
rword[pool_, wmin_, wmax_] := RandomChoice[pool, RandomInteger[{wmin, wmax}]];

(* ---- A: against NDSolve on a path without singular points *)
direct[word_, a_, b_] := Module[{n = Length[word], ks, y, tau, eqs, sol},
  ks = (FrobIntKernel[#, t] /. t -> a + tau (b - a)) (b - a) & /@ word;
  eqs = Join[Table[y[i]'[tau] == ks[[i]] If[i == n, 1, y[i + 1][tau]], {i, n}], Table[y[i][0] == 0, {i, n}]];
  sol = NDSolve[eqs, Table[y[i], {i, n}], {tau, 0, 1}, WorkingPrecision -> 45, PrecisionGoal -> Infinity,
     AccuracyGoal -> 26, MaxSteps -> 10^6, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
  (y[1] /. First[sol])[1]];
Do[Module[{w = rword[Join[rat, rootsB, rootsN, other], 1, 5], a = 1/5, b},
    b = RandomChoice[{2/5, 3/10 + I/4}];
    check["A " <> ToString[w, InputForm] <> " to " <> ToString[b, InputForm], FrobInt[w, {t, a, b}], direct[w, a, b], 10^-21]],
  {NC}];
Print["A done: ", ntest, " checks, ", nfail, " failures"];

(* ---- B: normal form *)
Do[Module[{w = rword[Join[rat, rootsB, rootsN], 1, 4], base = RandomChoice[{1, 0, 1/3}], x0, obj, nf, v1, v2},
    x0 = RandomChoice[{3, 2/3, 2 + I}];
    If[base === 0, w = DeleteCases[w, ker[1/((t - 5)^2 Sqrt[q])] | sqrt[b5]] /. {} -> {0}];
    obj = FrobInt[w, {t, base, x}];
    nf = Quiet[FrobIntReduce[obj], FrobIntReduce::base];
    check["B value " <> ToString[obj, InputForm] <> " at " <> ToString[x0, InputForm],
      FrobIntN[nf, x -> x0], FrobIntN[obj, x -> x0], 10^-25];
    If[Length[w] <= 3 && nf =!= obj,
      yes["B derivative " <> ToString[obj, InputForm], FrobIntReduce[D[nf, x] - D[obj, x]] === 0];
      yes["B idempotent " <> ToString[obj, InputForm], FrobIntReduce[nf] === nf]]],
  {NC}];
Print["B done: ", ntest, " checks, ", nfail, " failures"];

(* ---- C: derivative with respect to a parameter *)
py = t (t + 1) (t + y);
poolC = {0, -1, 1/y, 2 y, sqrt[py], comb[-1/3, py], comb[-y/2, py], nsqrt[t, py], sqrt[q], ker[1/(t + y)^2], sqrt[(t + y) (t + 5)]};
hq = 10^-22;
Do[Module[{w = rword[poolC, 1, 4], obj, d, dq, base = RandomChoice[{1, 0}]},
    If[FreeQ[w, y], w = Append[w, 1/y]];
    obj = FrobInt[w, {t, base, x}];
    dq = (FrobIntN[obj, {x -> 2, y -> 3/2 + hq}, "Digits" -> 80] - FrobIntN[obj, {x -> 2, y -> 3/2 - hq}, "Digits" -> 80])/(2 hq);
    d = FrobIntD[obj, y];
    check["C " <> ToString[obj, InputForm], FrobIntN[d, {x -> 2, y -> 3/2}, "Digits" -> 50], dq, 10^-32];
    If[Length[w] <= 3,
      check["C reduced " <> ToString[obj, InputForm], FrobIntN[Quiet[FrobIntReduce[d]], {x -> 2, y -> 3/2}, "Digits" -> 50], dq, 10^-32]]],
  {NC}];
Print["C done: ", ntest, " checks, ", nfail, " failures"];

(* ---- D: local series *)
ends = {  (* {path, a point near the end, pool} *)
  {{t, 1/5, 1}, 199/200, Join[{0, 1, -1, 2, -1/3}, {sqrt[q], sqrt[b5], sqrt[c3], comb[2, c3], nsqrt[t, q]}, other[[{1, 2, 4, 9}]]]},      (* not 1/(1 + K): K has a logarithm at 1 *)
  {{t, 1/2, 0}, 1/200, Join[{0, 1, -1, 2}, {sqrt[q], sqrt[p2], comb[-2, p2], nsqrt[t, q], sqrt[c3]}, other[[{1, 2, 4, 6}]]]},
  {{t, 1, 2}, 399/200, Join[{0, 1, 2, -1}, {comb[2, c3], sqrt[q], sqrt[s6]}, other[[{2, 3, 6}]]]},
  {{t, 1/5, 3/10}, 61/200, Join[rat, rootsB, other]},
  {{t, 1/5, 1/5 + I/5, 1}, 1 + (I - 4/5)/160, Join[{0, 1, -1, 2}, {sqrt[q], sqrt[b5], comb[2, c3]}]},
  {{t, 1/5, Infinity}, 2000, {-1, -3, sqrt[c3], sqrt[s6], comb[-1/3, q], sqrt[(t + 2) (t + 5)], ker[(t + 2)^(1/3)/(t + 3)]}},
  {{t, 0}, 1/200, Join[{0, 1, -1, 2}, {sqrt[q], sqrt[p2], nsqrt[t, q], sqrt[c3]}, other[[{1, 2, 4}]]]}};
Do[Module[{e = RandomChoice[ends], w, s, pth, v},
    w = rword[e[[3]], 1, 4];
    s = FrobIntSeries[w, e[[1]], 4, "Digits" -> 30];
    pth = If[Length[e[[1]]] == 2, {t, e[[1, 2]], e[[2]]}, Append[Most[e[[1]]], e[[2]]]];
    v = FrobInt[w, pth];
    check["D " <> ToString[w, InputForm] <> " " <> ToString[e[[1]], InputForm], s /. t -> e[[2]], v, 10^-7]],
  {2 NC}];
Print["D done: ", ntest, " checks, ", nfail, " failures"];

(* ---- E: several variables.  A word is independent of the path only if it is integrable; here the
   letters are functions of one combination u(x, y), so that the word is also a word in u *)
uforms[u_] := {dlog[u], dlog[1 - u], dlog[2 + u], dlog[1 + Sqrt[1 + u]], dlog[(Sqrt[4 + u] - 1)/(Sqrt[4 + u] + 1)],
   dlog[Sqrt[1 + u] + Sqrt[4 + u]], dlog[1 + u^2]};
Do[Module[{uu = RandomChoice[{x y, x, x + y^2, x^2 y + y}], w, k, p0 = {1/3, 1/4}, p1 = {2/3, 3/4}, a, b, one},
    k = RandomChoice[Range[Length[uforms[t]]], RandomInteger[{1, 4}]];
    w = uforms[uu][[k]];
    a = FrobInt[w, {{x, y}, p0, {2/3, 1/4}, p1}]; b = FrobInt[w, {{x, y}, p0, {1/3, 3/4}, p1}];
    one = FrobInt[uforms[t][[k]], {t, uu /. Thread[{x, y} -> p0], uu /. Thread[{x, y} -> p1]}];
    check["E two paths " <> ToString[w, InputForm], a, b, 10^-24];
    check["E one variable " <> ToString[w, InputForm], a, one, 10^-24]],
  {NC}];
Print["E done: ", ntest, " checks, ", nfail, " failures"];

(* ---- F: constants at special points *)
cst[w_, ref_] := check["F " <> ToString[w], FrobInt[w, {t, 0, 1}], ref, 10^-27];
cst[{0, 1}, -Zeta[2]]; cst[{0, 0, 1}, -Zeta[3]]; cst[{0, 0, 0, 1}, -Zeta[4]]; cst[{0, 0, 0, 0, 1}, -Zeta[5]];
cst[{0, 1, 1}, Zeta[3]]; cst[{-1}, Log[2]]; cst[{0, -1}, Pi^2/12]; cst[{0, 0, -1}, 3 Zeta[3]/4];
cst[{-1, -1, -1}, Log[2]^3/6]; cst[{0, 1, 0, 1}, 3 Zeta[4]/4]; cst[{0, 0, 1, 1}, Zeta[4]/4];     (* zeta(2,2), zeta(3,1) *)
cst[{0, 0, 0, 0, 0, 0, 0, 1}, -Zeta[8]];
check["F Legendre relation", With[{m = 1/3},
   (* K(m) E(1-m) + E(m) K(1-m) - K(m) K(1-m) = Pi/2, the four periods from FrobInt *)
   Module[{k1, e1, k2, e2, pm = (1 - t^2) (1 - m t^2), pc = (1 - t^2) (1 - (1 - m) t^2)},
    k1 = FrobInt[{sqrt[pm]}, {t, 0, 1}]; k2 = FrobInt[{sqrt[pc]}, {t, 0, 1}];
    e1 = FrobInt[{ker[(1 - m t^2)/Sqrt[pm]]}, {t, 0, 1}]; e2 = FrobInt[{ker[(1 - (1 - m) t^2)/Sqrt[pc]]}, {t, 0, 1}];
    k1 e2 + e1 k2 - k1 k2]], Pi/2, 10^-27];
check["F Beta function at two singular points", FrobInt[{ker[t^(-2/3) (1 - t)^(1/5)]}, {t, 0, 1}], Beta[1/3, 6/5], 10^-27];
check["F complete integral to infinity", FrobInt[{sqrt[c3]}, {t, 0, Infinity}], 2 CarlsonRF[1, 2, 3], 10^-27];
check["F between two branch points", FrobInt[{sqrt[-q]}, {t, -1, 0}], NIntegrate[1/Sqrt[-s (s + 1) (s + 4) (s + 9)], {s, -1, 0},
    WorkingPrecision -> 40, PrecisionGoal -> 12, MaxRecursion -> 30], 10^-10];
Print["F done: ", ntest, " checks, ", nfail, " failures"];

FrobIntQuit[];
Print["seal test of the interface: ", ntest, " checks, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
