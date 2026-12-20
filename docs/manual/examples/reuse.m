(* Run from the source root after building the native worker. *)
Get[FileNameJoin[{Directory[], "mathematica", "FrobInt.wl"}]];
h = FrobIntCompile[{{-1}, {-1, -1}}, {t, 0, 1}, "Digits" -> 40];
vals = FrobIntAt[h, {1/2, 1}, {2}];
Print[vals];
FrobIntClose[h];
FrobIntQuit[];

If[!TrueQ[Dimensions[vals] == {2, 1} &&
   Max[Abs[Flatten[vals] - Log[{3/2, 2}]^2/2]] < 10^-38], Exit[1]];
