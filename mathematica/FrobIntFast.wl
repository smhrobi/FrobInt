(* SPDX-License-Identifier: GPL-3.0-or-later *)
(* Optional operations sharing the existing FrobInt process. Load via FrobInt.wl. *)
FrobIntCompile::usage = "FrobIntCompile[words, {t, a, b}, \"Digits\" -> 35] compiles a list of words on the final ordinary interval. Use exact rational coordinates.";
FrobIntOpen::usage = "FrobIntOpen[path] opens saved words or a .fic, .fip or .fis2 table. FrobIntOpen[path, source] also verifies the original .fis or .fi for a .fic table.";
FrobIntAt::usage = "FrobIntAt[handle, points] returns a matrix with one row per point. Supply a list of rational numbers for words or a list of rational pairs for SIDIS. The optional third argument selects columns by one-based indices.";
FrobIntSave::usage = "FrobIntSave[handle, path] saves a compiled expansion to a new file.";
FrobIntClose::usage = "FrobIntClose[handle] releases one compiled expansion. FrobIntQuit[] releases all expansions.";

fintFastRequest[fint$msg_Association] := Module[{fint$reply, fint$json},
  fint$json = ExportString[fint$msg, "RawJSON", "Compact" -> True];
  If[!StringQ[fint$json], Return[$Failed]];
  fint$reply = fintAsk["FAST " <> fint$json];
  If[fint$reply === $Failed || fint$reply === {}, Return[$Failed]];
  If[StringStartsQ[First[fint$reply], "FAIL"],
    Message[FrobInt::engine, First[fint$reply]]; Return[$Failed]];
  ImportString[First[fint$reply], "RawJSON"]];

Options[FrobIntCompile] = {"Digits" -> 35, "Bow" -> "Below", "GuardBits" -> 64, "Algebraic" -> {}};
FrobIntCompile[fint$words : {__List}, fint$spec : {_Symbol, (_Integer | _Rational) ..}, fint$opts : OptionsPattern[]] :=
  Module[{fint$lets, fint$rows, fint$idx, fint$req, fint$options},
    If[Length[fint$spec] < 3 || !fintReadyQ[fint$words, fint$spec, {fint$opts}], Return[$Failed]];
    {fint$lets, fint$rows, fint$idx} = fintWordRows[fint$words];
    fint$options = Join[{fint$opts}, Options[FrobIntCompile], Options[FrobInt]];
    fint$req = Block[{$fintCompile = True, $fintSeries = None},
      Catch[fintRun[fint$lets, fint$rows, fint$spec, None, fint$options], fintCompileTag]];
    If[!StringQ[fint$req], Return[$Failed]];
    fintFastRequest[<|"action" -> "compile", "request" -> fint$req, "indices" -> fint$idx|>]];

FrobIntOpen[fint$path_String, fint$source_:None] :=
  fintFastRequest[<|"action" -> "open", "file" -> ExpandFileName[fint$path],
    "source" -> If[StringQ[fint$source], ExpandFileName[fint$source], Null]|>];

fintFastReal[fint$s_String, fint$d_] := If[fint$s === "0", 0,
    SetPrecision[ToExpression[StringReplace[fint$s, "e" -> "*^"]], fint$d]];

FrobIntAt[fint$handle_Association, fint$pts_List, fint$columns_:All] :=
  Module[{fint$d = fint$handle["Digits"], fint$input, fint$cols, fint$result},
    If[fint$pts === {}, Return[{}]];
    If[!If[fint$handle["Dimensions"] === 1,
      MatchQ[fint$pts, {(_Integer | _Rational) ..}],
      MatchQ[fint$pts, {{(_Integer | _Rational), (_Integer | _Rational)} ..}]], Return[$Failed]];
    fint$input = StringRiffle[ToString[#, InputForm] & /@ Flatten[fint$pts], " "];
    fint$cols = If[fint$columns === All, Lookup[fint$handle, "WordColumns", Null], fint$columns];
    If[!(fint$cols === Null || MatchQ[fint$cols, {__Integer}]) ||
        !StringMatchQ[fint$handle["Handle"], RegularExpression["[0-9a-f]{32}"]] || !IntegerQ[fint$d], Return[$Failed]];
    fint$result = fintAsk[StringRiffle[{"FAST BATCH", fint$handle["Handle"], ToString[fint$d],
       If[fint$cols === Null, "*", StringRiffle[ToString /@ fint$cols, ","]], fint$input}, " "]];
    If[fint$result === $Failed || fint$result === {}, Return[$Failed]];
    If[StringStartsQ[First[fint$result], "FAIL"],
      Message[FrobInt::engine, First[fint$result]]; Return[$Failed]];
    fint$result = StringSplit[First[fint$result]];
    If[Length[fint$result] =!= 2 Length[fint$pts] Length[If[fint$cols === Null, fint$handle["Columns"], fint$cols]] ||
       !And @@ StringMatchQ[fint$result, RegularExpression["-?[0-9]+([.][0-9]*)?(e[+-]?[0-9]+)?"]], Return[$Failed]];
    Partition[(fintFastReal[#[[1]], fint$d] + I fintFastReal[#[[2]], fint$d] & /@ Partition[fint$result,2]),
       Quotient[Length[fint$result], 2 Length[fint$pts]]]];

FrobIntSave[fint$handle_Association, fint$path_String] := fintFastRequest[<|"action" -> "save",
    "id" -> fint$handle["Handle"], "file" -> ExpandFileName[fint$path]|>];
FrobIntClose[fint$handle_Association] := fintFastRequest[<|"action" -> "close", "id" -> fint$handle["Handle"]|>];
