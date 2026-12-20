(* Start a fresh kernel at the repository root with FROBINT_PYTHON set. *)
Get[FileNameJoin[{Directory[], "FrobInt.wl"}]];
v = FrobInt[{0, 1}, {t, 0, 1/2}, "Digits" -> 40];
p = (1 - t^2) (1 - t^2/3);
k = FrobInt[{sqrt[p]}, {t, 0, 1}, "Digits" -> 40];
Print["G(0,1;1/2) = ", v];
Print["K(1/3) = ", k];
FrobIntQuit[];
If[!TrueQ[Max[Abs[{v - Log[2]^2/2 + Pi^2/12, k - EllipticK[1/3]}]] < 10^-39],
   Exit[1]];
