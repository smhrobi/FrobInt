book = Get["examples/FrobInt.nb"];
If[Head[book] =!= Notebook, Exit[1]];
inputs = Cases[book, Cell[BoxData[b_], "Input", ___] :> ToExpression[b, StandardForm, HoldComplete], Infinity];
If[Length[inputs] != 16, Print["Unexpected cell count ",Length[inputs]];Exit[1]];
(* Substitute the path usually supplied by the notebook front end.
   A command-line test can override the interpreter with FROBINT_PYTHON. *)
inputs = inputs /. HoldPattern[NotebookDirectory[]] -> FileNameJoin[{Directory[], "examples"}];
If[StringQ[Environment["FROBINT_PYTHON"]],
  inputs = inputs /. HoldPattern[Set[$FrobIntPython, _]] :> Set[$FrobIntPython, Environment["FROBINT_PYTHON"]]];
values = ReleaseHold /@ inputs;
Print["Checks passed ", Count[values, True], ", cells ", Length[inputs]];
Exit[If[Count[values, True] == 5 && Count[values, False | $Failed] == 0, 0, 1]];
