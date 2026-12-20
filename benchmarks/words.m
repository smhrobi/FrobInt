(* In a fresh kernel. The warm timings include Mathematica/Python data exchange. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
words = {{ker[EllipticK[t]], ker[EllipticK[t]], -1}, {-1,-1}};
points = Table[1/4 + j/128, {j,1,64}];
FrobInt[{-1},{t,0,1}];
build = First@AbsoluteTiming[h = FrobIntCompile[words,{t,1/4,3/4},"Digits"->35]];
If[!AssociationQ[h], Exit[1]];
original = Median@Table[First@AbsoluteTiming[old = Table[FrobInt[words,{t,1/4,u},"Digits"->35],{u,points}]],{3}];
FrobIntAt[h,{First[points]}];
compiled = Median@Table[First@AbsoluteTiming[v = FrobIntAt[h,points]],{5}];
err = Max[Abs[SetPrecision[v,Infinity]-SetPrecision[old,Infinity]]];
Print[ExportString[<|"digits"->35,"points"->Length[points],"words"->Length[words],
    "build"->build,"original"->original,"compiled"->compiled,
    "maximum_absolute_midpoint"->N[err,MachinePrecision]|>, "RawJSON", "Compact" -> True]];
FrobIntClose[h]; FrobIntQuit[];
Exit[If[TrueQ[err < 10^-34] && Dimensions[v] === {64,2},0,1]];
