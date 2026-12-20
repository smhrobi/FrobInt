(* Run with math -script tests/test_mma_fast.m from the source directory. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "mathematica", "FrobInt.wl"}]];
failures = 0; count = 0;
check[name_, value_] := (count++; If[!TrueQ[value], failures++; Print["FAIL ",name], Print["ok ",name]]);
points = {0, 1/5, 1/2, 1};
ref = Table[{Log[1+x], Log[1+x]^2/2, 2 (Sqrt[1+x]-1), x/(1+x), Log[1+x]}, {x, points}];
h = FrobIntCompile[{{-1}, {-1,-1}, {sqrt[1+t]}, {ker[1/(1+t)^2]}, {-1}}, {t,0,1}, "Digits"->40];
check["compile rational and square root words",AssociationQ[h]];
If[AssociationQ[h],
  vals=FrobIntAt[h,points];
  check["all points",Max[Abs[vals-ref]]<10^-39];
  check["select columns",Max[Abs[FrobIntAt[h,points,{4,2}]-ref[[All,{4,2}]]]]<10^-39];
  check["reject extrapolation",Quiet[FrobIntAt[h,{2}]]===$Failed];
  path = FileNameJoin[{$TemporaryDirectory, CreateUUID[]<>".fiw"}];
  check["save", FrobIntSave[h,path]];
  check["release", FrobIntClose[h]];
  check["old handle", Quiet[FrobIntAt[h,{0}]]===$Failed];
  If[FileExistsQ[path],
    g = FrobIntOpen[path];
    check["read back", Max[Abs[FrobIntAt[g,points]-ref]]<10^-39];
    FrobIntClose[g]; DeleteFile[path]]];
check["original interface", Abs[FrobInt[{-1,-1},{t,0,1},"Digits"->40]-Log[2]^2/2]<10^-39];
check["compiled singularity rejected",Quiet[FrobIntCompile[{{0}},{t,-1,1}]]===$Failed];
h = FrobIntCompile[{{ker[EllipticK[t]]}}, {t, 1/4, 2/3}, "Digits"->35];
check["compile holonomic letter",AssociationQ[h]];
If[AssociationQ[h],
  val = FrobIntAt[h,{1/2}][[1,1]];
  check["elliptic letter vs original",Abs[val-FrobInt[{ker[EllipticK[t]]},{t,1/4,1/2},"Digits"->36]]<10^-34];
  FrobIntClose[h]];
FrobIntQuit[];
Print[count, " tests, ", failures, " failures"];
Exit[If[TrueQ[failures==0 && count>0],0,1]];
