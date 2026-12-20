(* FrobIntSolve: systems dg = A(t, eps) g whose part at eps = 0 is not zero *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Norm[Flatten[{val - ref}]]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 68], " diff ", ScientificForm[N[d, 3]]]];
(* 1. no part at eps = 0: the same as FrobIntSystem *)
M1 = {{1, 2}, {0, -1}}; M2 = {{0, 1}, {3, 1}}; p1 = (t + 2) (t + 5);
s1 = FrobIntSystem[{M1, M2}, {-1, sqrt[p1]}, {2, 5}, {t, 1/2, 2}, "Order" -> 3];
s2 = FrobIntSolve[eps (M1/(t + 1) + M2/Sqrt[p1]), eps, {2, 5}, {t, 1/2, 2}, "Order" -> 3];
check["eps-form system: FrobIntSolve = FrobIntSystem", s2, s1, 10^-27];
(* 2. the elliptic period system: A0 = companion matrix of the equation of K(t) *)
A0 = {{0, 1}, {1/(4 t (1 - t)), -(1 - 2 t)/(t (1 - t))}};
Kp[m_] := (EllipticE[m] - (1 - m) EllipticK[m])/(2 m (1 - m));
t0 = 1/4; t1 = 2/3; c = 3;
sol = FrobIntSolve[A0 + eps c/(t + 1) IdentityMatrix[2], eps, {EllipticK[t0], Kp[t0]}, {t, t0, t1}, "Order" -> 4, "Digits" -> 40];
ref = Table[(c Log[(1 + t1)/(1 + t0)])^n/n! {EllipticK[t1], Kp[t1]}, {n, 0, 4}];
check["elliptic block at eps^0 with a scalar eps part: closed form", sol, ref, 10^-36];
(* 3. a generic system against NDSolve at a fixed value of eps *)
B0 = {{1/(t + 2), 1/t, 0}, {2/(t - 3), 1/(t + 1), 1}, {t/(t + 4), 0, -1/(2 t)}};
B1 = {{1/t, 0, 1/(t + 1)}, {1/Sqrt[t + 1], 2/(t + 2), 0}, {1, 1/(t - 3), 1/Sqrt[t (t + 4)]}};
B2 = {{0, 1/(t + 5), 0}, {0, 0, 1/t}, {1/(t + 1), 0, 0}};
gi = {1, -2, 1/2}; e0 = 1/40;
sol = FrobIntSolve[B0 + eps B1 + eps^2 B2, eps, gi, {t, 1/2, 2}, "Order" -> 14, "Digits" -> 30];
sum = Sum[e0^n sol[[n + 1]], {n, 0, 14}];
nd = NDSolveValue[{y'[t] == ((B0 + e0 B1 + e0^2 B2) . y[t]), y[1/2] == gi}, y[2], {t, 1/2, 2},
    WorkingPrecision -> 45, PrecisionGoal -> 25, AccuracyGoal -> 25, MaxSteps -> 10^6];
check["3x3 system, non-zero A0, roots in A1, eps^2 term: sum of the series vs NDSolve", sum, nd, 10^-18];
(* 4. two variables: flat connection  A = dPhi Phi^-1 + eps dL,  L = log(1 + x y) + log(x + y^2) *)
Ph = {{1 + x y, x/(1 + y)}, {y^2, 1 + x^2}}; L = Log[(1 + x y) (x + y^2)];
Ax = Together[D[Ph, x] . Inverse[Ph]] + eps D[L, x] IdentityMatrix[2];
Ay = Together[D[Ph, y] . Inverse[Ph]] + eps D[L, y] IdentityMatrix[2];
P0 = {1/3, 1/2}; P1 = {3/2, 2}; gv = {1, 3};
cf = Table[(((L /. Thread[{x, y} -> P1]) - (L /. Thread[{x, y} -> P0]))^n/n!) (Ph /. Thread[{x, y} -> P1]) . Inverse[Ph /. Thread[{x, y} -> P0]] . gv, {n, 0, 3}];
check["two variables, flat connection with A0 != 0: straight line", FrobIntSolve[{Ax, Ay}, eps, gv, {{x, y}, P0, P1}, "Order" -> 3], cf, 10^-26];
check["   the same along two legs", FrobIntSolve[{Ax, Ay}, eps, gv, {{x, y}, P0, {1, 1/3}, P1}, "Order" -> 3], cf, 10^-26];
tm = First@AbsoluteTiming[FrobIntSolve[A0 + eps c/(t + 1) IdentityMatrix[2], eps, {EllipticK[t0], Kp[t0]}, {t, t0, t1}, "Order" -> 4]];
Print["time, elliptic 2x2 block to eps^4, 30 digits: ", Round[1000 tm, 0.1], " ms"];
FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
