(* Matrix atoms (release 2.4): FrobIntSolve's values for the 2x2 and 3x3 examples of test_mma4.m at 60 digits.
   test_mat.py compares the matrix atoms of the engine with the stored values (mat_ref_mma4.txt); this file checks
   the stored values against FrobIntSolve.  math -script test_mma10.m write   writes the file. *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
nfail = 0; ntest = 0;
check[name_, val_, ref_, tol_] := Module[{d = Norm[Flatten[{val - ref}]]},
  ntest++; If[!TrueQ[d < tol], nfail++];
  Print[If[TrueQ[d < tol], "ok   ", "FAIL "], StringPadRight[name, 68], " diff ", ScientificForm[N[d, 3]]]];
(* the elliptic period system, scalar eps part *)
A0 = {{0, 1}, {1/(4 t (1 - t)), -(1 - 2 t)/(t (1 - t))}};
Kp[m_] := (EllipticE[m] - (1 - m) EllipticK[m])/(2 m (1 - m));
t0 = 1/4; t1 = 2/3; c = 3;
s2 = FrobIntSolve[A0 + eps c/(t + 1) IdentityMatrix[2], eps, {EllipticK[t0], Kp[t0]}, {t, t0, t1}, "Order" -> 4, "Digits" -> 60];
(* the generic 3x3 system with roots in A1 and an eps^2 term *)
B0 = {{1/(t + 2), 1/t, 0}, {2/(t - 3), 1/(t + 1), 1}, {t/(t + 4), 0, -1/(2 t)}};
B1 = {{1/t, 0, 1/(t + 1)}, {1/Sqrt[t + 1], 2/(t + 2), 0}, {1, 1/(t - 3), 1/Sqrt[t (t + 4)]}};
B2 = {{0, 1/(t + 5), 0}, {0, 0, 1/t}, {1/(t + 1), 0, 0}};
gi = {1, -2, 1/2};
s3 = FrobIntSolve[B0 + eps B1 + eps^2 B2, eps, gi, {t, 1/2, 2}, "Order" -> 6, "Digits" -> 60];
rat[x_] := Rationalize[x, 10^-72];
rows = Join[
   Flatten[Table[{"e2", n, a, rat[Re[s2[[n + 1, a + 1]]]], rat[Im[s2[[n + 1, a + 1]]]]}, {n, 0, 4}, {a, 0, 1}], 1],
   Flatten[Table[{"e3", n, a, rat[Re[s3[[n + 1, a + 1]]]], rat[Im[s3[[n + 1, a + 1]]]]}, {n, 0, 6}, {a, 0, 2}], 1]];
file = FileNameJoin[{DirectoryName[$InputFileName], "mat_ref_mma4.txt"}];
If[MemberQ[Join[$ScriptCommandLine, $CommandLine], "write"],
  Export[file, StringRiffle[StringRiffle[{#[[1]], ToString[#[[2]]], ToString[#[[3]]], ToString[#[[4]], InputForm],
       ToString[#[[5]], InputForm]}, " "] & /@ rows, "\n"] <> "\n", "Text"];
  Print["written: ", file]];
stored = Select[StringSplit[#] & /@ StringSplit[Import[file, "Text"], "\n"], Length[#] == 5 &];
val[r_] := ToExpression[r[[4]]] + I ToExpression[r[[5]]];
st2 = Table[val[SelectFirst[stored, #[[1]] == "e2" && #[[2]] == ToString[n] && #[[3]] == ToString[a] &]], {n, 0, 4}, {a, 0, 1}];
st3 = Table[val[SelectFirst[stored, #[[1]] == "e3" && #[[2]] == ToString[n] && #[[3]] == ToString[a] &]], {n, 0, 6}, {a, 0, 2}];
check["2x2 elliptic block: FrobIntSolve = stored values (orders 0..4)", s2, st2, 10^-55];
ref2 = Table[(c Log[(1 + t1)/(1 + t0)])^n/n! {EllipticK[t1], Kp[t1]}, {n, 0, 4}];
check["2x2 elliptic block: stored values = closed form", N[st2, 80] - N[ref2, 80], 0, 10^-55];
check["3x3 system: FrobIntSolve = stored values (orders 0..6)", s3, st3, 10^-55];
check["control: a planted change of one stored value is caught", 1,
  If[Norm[Flatten[s3 - ReplacePart[st3, {2, 2} -> st3[[2, 2]] + 10^-50]]] > 10^-55, 1, 0], 1/2];
FrobIntQuit[];
Print[ntest, " tests, ", nfail, " failures"];
If[MemberQ[$CommandLine, "--check"], Exit[If[TrueQ[nfail == 0 && ntest > 0], 0, 1]]];
