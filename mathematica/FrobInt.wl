(* ::Package:: *)
(* SPDX-License-Identifier: GPL-3.0-or-later *)

(* ============================================================================
   FrobInt.wl -- FrobInt, Mathematica interface

   FrobInt is the successor of FrobGGPL 0.2: the same letters, any kernel, any number of digits.

   Iterated integrals

      G(w1, ..., wn ; t0 -> t1) = Int_{t0}^{t1} k_{w1}(t) Int_{t0}^{t} k_{w2}(t') ... ,

   in one or several variables, evaluated to any number of digits by the engine
   engine_py/frobint.py (numerical Frobenius series, FLINT ball arithmetic).

   Letters in one variable t
      a  (a number)        1/(t - a)
      sqrt[p]              1/Sqrt[p]
      comb[a, p]           1/((t - a) Sqrt[p])
      nsqrt[q, p]          q/Sqrt[p]
      ncomb[a, q, p]       q/((t - a) Sqrt[p])
      ker[f]               the kernel f(t)
      dlog[f]              d log f / dt
   Letters in several variables (one-forms)
      dlog[f]              d log f
      form[{f1, ..., fn}]  f1 dx1 + ... + fn dxn    (closed, for a path-independent result)

   What f may contain
      * rational functions of the variables;
      * any power p^e of a polynomial p with a numerical exponent e: square roots, cube roots,
        real and complex powers;
      * holonomic functions of the variables: EllipticK, EllipticE, Hypergeometric2F1,
        HypergeometricPFQ, Bessel functions, Log, ArcTan, ..., and DifferentialRoot objects,
        in integer powers (also negative).
      Any rational expression of these is a kernel.

   Main functions
      FrobInt[word, {t, t0, t1}]                    one word
      FrobInt[{word1, word2, ...}, {t, t0, t1}]     several words (shared suffixes)
      FrobInt[..., {t, t0, w1, ..., t1}]            a path through the points w1, ...
      FrobInt[word, {{x, y}, P0, P1, ...}]          several variables: straight lines P0 -> P1 -> ...
      FrobIntSystem[{M1, ...}, {letter1, ...}, g0, pathspec, "Order" -> n]
                                                     dg = eps Sum_l M_l omega_l g, order by order
      FrobIntSolve[A, eps, g0, pathspec, "Order" -> n]
                                                     dg = A(vars, eps) g with any A at eps = 0
                                                     (elliptic and higher blocks given by their
                                                     differential equations)
      FrobIntN[expr, {x -> x0, ...}, "Digits" -> n] the number for an expression that contains
                                                     FrobInt[...] with symbols (see below)
      FrobIntKernel[letter, t]                      the kernel of a letter
      FrobIntInfo[]                                 error estimate, charts and time of the last call
      FrobIntRecognize[value, basis]                integer relation against a list of constants
      FrobIntQuit[]                                 stop the engine process
   Options
      "Digits" -> 30        number of correct digits requested (any number)
      "Bow" -> "Below"      side on which a singular point ON the path is passed:
                            "Below" = the path is moved by -i0 times its direction
      "StepRatio" -> 1/4    step size in units of the radius of convergence
      "AllPoints" -> False  True: the values at every point of the path
      "Algebraic" -> {u -> {P, u0}, ...}
                            the symbol u in the letters is the algebraic function with P(vars, u) = 0
                            that is nearest to u0 at the base point (roots of cubics, ...)

   Symbolic results
      FrobInt[word, path] with symbols in the letters or in the points of the path is not
      evaluated: it is the name of the function, and a result is written as an ordinary
      expression in such objects,
         res = Pi^2/6 FrobInt[{0, 1/y}, {t, 0, x}] + 2 FrobInt[{sqrt[t (t + 4)], -1}, {t, 0, x}]^2
      It becomes a number when the symbols are replaced by numbers:
         res /. {x -> 9/10, y -> 1/3}                              30 digits
         FrobIntN[res, {x -> 9/10, y -> 1/3}, "Digits" -> 100]     any digits; words with the same
                                                                   path are evaluated together
      D[res, x] works for the end point and for the base point of a path in one variable.

   Conventions
      * leftmost letter = outermost integration;
      * p^e = Exp[e Log[p]] with the principal logarithm at the base point (at a base point where
        p vanishes: just after it along the path), continued along the path;
      * holonomic functions have their Mathematica values at the base point and are continued
        along the path;
      * a base point at a singular point is regularised: G(0; 0 -> x) = Log[x];
      * the path may end at a singular point or at Infinity (DirectedInfinity[z]: along the
        direction z from the last finite point); the regularised value is returned.
   ============================================================================ *)

If[!ValueQ[FrobIntVersion],

FrobIntVersion = "2.7.0rc1";
$FrobIntDir = DirectoryName[$InputFileName];
$FrobIntEngine = FileNameJoin[{ParentDirectory[$FrobIntDir], "engine_py", "frobint.py"}];
If[!ValueQ[$FrobIntPython], $FrobIntPython = Replace[Environment["FROBINT_PYTHON"], Except[_String] -> "python3"]];
$FrobIntProc = None;
$FrobIntLast = <||>;
Print["FrobInt ", FrobIntVersion,
  " -- iterated integrals beyond polylogarithms, any number of digits"];
Print["  letters: a | sqrt[p] | comb[a,p] | nsqrt[q,p] | ncomb[a,q,p] | ker[f] | dlog[f] | form[{f1,..}]"];

FrobInt::letter = "`1` is not a letter.";
FrobInt::rad = "The base `1` of a non-integer power is not a polynomial in the variables.";
FrobInt::engine = "The engine reported: `1`";
FrobInt::start = "Cannot start the engine (`1`). Set $FrobIntPython and check that python-flint is installed.";
FrobInt::normal = "Cannot bring the kernel `1` to normal form.";
FrobInt::ode = "No linear differential equation with polynomial coefficients was found for `1`.";
FrobInt::base = "The base point of FrobIntSolve must be a regular point of the system.";
FrobInt::a0 = "The part of the system at eps = 0 must be a matrix of rational functions.";
FrobInt::corner = "A corner of a path in several variables lies on a singular point; only the first \
and the last point may be singular.";

(* ---------- inert form of a kernel ----------------------------------------
   fintP[p, e] : the power p^e (p polynomial, e not an integer)
   fintH[a]    : a holonomic function a of the variables                       *)

$FrobIntHolHeads = {EllipticK, EllipticE, EllipticF, EllipticPi, Hypergeometric2F1,
   HypergeometricPFQ, Hypergeometric1F1, Hypergeometric0F1, HypergeometricU, BesselJ, BesselY,
   BesselI, BesselK, LegendreP, LegendreQ, AiryAi, AiryBi, Log, ArcTan, ArcSin, ArcCos,
   ArcTanh, ArcSinh, Erf};

fintholQ[fint$a_, fint$vars_] := !FreeQ[fint$a, Alternatives @@ fint$vars] &&
   (MemberQ[$FrobIntHolHeads, Head[fint$a]] || MatchQ[fint$a, Power[E, _]] || MatchQ[Head[fint$a], _DifferentialRoot]);

fintpow[fint$p_, fint$r_, fint$vars_] := Module[{fint$rr = If[Precision[fint$r] === Infinity, fint$r, Rationalize[fint$r, 10^-12]]},
  If[PolynomialQ[fint$p, fint$vars], fintP[Expand[fint$p], fint$rr],
    Message[FrobInt::rad, fint$p]; Throw[$Failed, finttag]]];

fintinert[fint$f_, fint$vars_] := fint$f /. {
    fint$a_ /; fintholQ[fint$a, fint$vars] :> fintH[fint$a],
    Power[fint$p_, fint$r_] /; (NumericQ[fint$r] && !IntegerQ[fint$r] && !FreeQ[fint$p, Alternatives @@ fint$vars]) :> fintpow[fint$p, fint$r, fint$vars]};

(* a letter -> {type, expression in inert form};  type "ker" | "dlog" | "form" *)
fintPre[fint$a_?NumericQ, {fint$t_}] := {"ker", 1/(fint$t - fint$a)};
fintPre[sqrt[fint$p_], {fint$t_}] := {"ker", fintP[Expand[fint$p], -1/2]};
fintPre[comb[fint$a_, fint$p_], {fint$t_}] := {"ker", fintP[Expand[fint$p], -1/2]/(fint$t - fint$a)};
fintPre[nsqrt[fint$q_, fint$p_], {fint$t_}] := {"ker", fint$q fintP[Expand[fint$p], -1/2]};
fintPre[ncomb[fint$a_, fint$q_, fint$p_], {fint$t_}] := {"ker", fint$q fintP[Expand[fint$p], -1/2]/(fint$t - fint$a)};
fintPre[ker[fint$f_], fint$vars : {_}] := {"ker", fintinert[fint$f, fint$vars]};
fintPre[dlog[fint$f_], fint$vars_] := {"dlog", fintinert[fint$f, fint$vars]};
fintPre[form[fint$fs_List], fint$vars_] /; Length[fint$fs] == Length[fint$vars] := {"form", fintinert[fint$fs, fint$vars]};
fintPre[fint$x_, _] := (Message[FrobInt::letter, fint$x]; Throw[$Failed, finttag]);

(* ---------- atoms: generators of the roots, other powers, holonomic functions *)

fintCollect[fint$pre_List] := Module[{fint$bases, fint$gens = {}, fint$ws = {}, fint$rules = {}, fint$exps, fint$rat, fint$oth, fint$n, fint$g, fint$w,
   fint$hols, fint$hs},
  fint$bases = DeleteDuplicates[Cases[fint$pre, fintP[fint$p_, _] :> fint$p, {0, Infinity}]];
  Do[
    fint$exps = DeleteDuplicates[Cases[fint$pre, fintP[fint$bases[[fint$j]], fint$e_] :> fint$e, {0, Infinity}]];
    fint$rat = Select[fint$exps, MatchQ[#, _Rational | _Integer] &]; fint$oth = Complement[fint$exps, fint$rat];
    If[fint$rat =!= {},
      fint$n = LCM @@ Denominator[fint$rat]; fint$g = Unique["g"]; AppendTo[fint$gens, {fint$g, fint$n, fint$j}];
      With[{fint$b = fint$bases[[fint$j]], fint$gg = fint$g, fint$nn = fint$n},
        AppendTo[fint$rules, fintP[fint$b, fint$e_Rational] :> fint$gg^(fint$e fint$nn)]]];
    Do[fint$w = Unique["w"]; AppendTo[fint$ws, {fint$w, fint$j, fint$e}];
      AppendTo[fint$rules, fintP[fint$bases[[fint$j]], fint$e] -> fint$w], {fint$e, fint$oth}],
    {fint$j, Length[fint$bases]}];
  fint$hols = DeleteDuplicates[Cases[fint$pre, fintH[fint$a_] :> fint$a, {0, Infinity}]];
  fint$hs = Table[Unique["h"], {Length[fint$hols]}];
  Do[AppendTo[fint$rules, fintH[fint$hols[[fint$a]]] -> fint$hs[[fint$a]]], {fint$a, Length[fint$hols]}];
  <|"bases" -> fint$bases, "gens" -> fint$gens, "ws" -> fint$ws, "hols" -> fint$hols, "hs" -> fint$hs, "rules" -> fint$rules|>];

(* the linear differential equation of a function of t: {P0, ..., Pr} *)
fintODE[fint$a_, fint$t_] := fintODE[fint$a, fint$t] = Module[{fint$dr, fint$fn, Y, fint$eq, fint$lhs, fint$r, fint$ps, fint$den},
  fint$dr = Quiet[DifferentialRootReduce[fint$a, fint$t]];
  If[!MatchQ[fint$dr, DifferentialRoot[__][_]], Message[FrobInt::ode, fint$a]; Throw[$Failed, finttag]];
  fint$fn = fint$dr[[0, 1]];
  fint$eq = First[fint$fn[Y, fint$t]];
  fint$lhs = fint$eq[[1]] - fint$eq[[2]];
  fint$r = Max[Cases[fint$lhs, Derivative[fint$k_][Y][fint$t] :> fint$k, {0, Infinity}], 0];
  fint$ps = Table[Coefficient[fint$lhs, If[fint$i == 0, Y[fint$t], Derivative[fint$i][Y][fint$t]]], {fint$i, 0, fint$r}];
  fint$ps = Together[fint$ps];
  fint$den = PolynomialLCM @@ Denominator[fint$ps];
  fint$ps = Expand[Together[fint$ps fint$den]];
  If[!AllTrue[fint$ps, PolynomialQ[#, fint$t] &], Message[FrobInt::ode, fint$a]; Throw[$Failed, finttag]];
  fint$ps];

(* an algebraic function u(t) with rel(t, u) = 0: its linear differential equation {P0, ..., Pr},
   the derivatives u, u', ..., as polynomials in u, and u' *)
fintAlgODE[fint$rel_, fint$u_, fint$t_] := fintAlgODE[fint$rel, fint$u, fint$t] = Module[
  {fint$n = Exponent[fint$rel, fint$u], fint$gcd, fint$aa, fint$bb, fint$up, fint$dd, fint$vs, fint$mat, fint$ns = {}, fint$a, fint$m = 1, fint$den, fint$ps},
  {fint$gcd, {fint$aa, fint$bb}} = PolynomialExtendedGCD[D[fint$rel, fint$u], fint$rel, fint$u];
  fint$up = Collect[PolynomialRemainder[Expand[-D[fint$rel, fint$t] fint$aa/fint$gcd], fint$rel, fint$u], fint$u, Together];
  fint$dd[fint$e_] := Collect[PolynomialRemainder[Expand[D[fint$e, fint$t] + D[fint$e, fint$u] fint$up], fint$rel, fint$u], fint$u, Together];
  fint$vs = NestList[fint$dd, fint$u, fint$n];
  fint$mat = PadRight[CoefficientList[#, fint$u], fint$n] & /@ fint$vs;
  While[fint$m <= fint$n, fint$ns = NullSpace[Transpose[Take[fint$mat, fint$m + 1]]]; If[fint$ns =!= {}, Break[]]; fint$m++];
  fint$a = Together[First[fint$ns]];
  fint$den = PolynomialLCM @@ Denominator[fint$a];
  fint$ps = Expand[Together[fint$a fint$den]];
  {fint$ps, fint$vs, fint$up}];

(* ---------- normal form: sum of terms  R(t) * monomial in the atoms -------- *)

(* gens: {{g, rel}, ...} with rel(t, g) = 0 (roots g^n - p, or any algebraic function);
   others: symbols of the remaining atoms.  Returns a list of {N, D, {{symbol, power}, ...}} *)
fintNormalOne[F_, fint$t_, fint$gens_List, fint$others_List] := Module[
  {fint$tg, fint$num, fint$den, fint$res, fint$gcd, fint$a, fint$b, fint$cof, fint$fl, fint$dent = 1, fint$mono = {}, fint$drest = 1, fint$rulesC, fint$syms, fint$out, fint$dout},
  fint$tg = Together[F]; fint$num = Numerator[fint$tg]; fint$den = Denominator[fint$tg];
  Do[With[{fint$g = fint$gg[[1]], fint$m = fint$gg[[2]]},
      If[!FreeQ[fint$den, fint$g],
        fint$res = Resultant[fint$den, fint$m, fint$g];
        {fint$gcd, {fint$a, fint$b}} = PolynomialExtendedGCD[fint$den, fint$m, fint$g];
        fint$cof = Together[fint$res fint$a/fint$gcd];
        fint$num = Expand[fint$num fint$cof]; fint$den = fint$res];
      fint$num = PolynomialRemainder[Expand[fint$num], fint$m, fint$g]],
    {fint$gg, fint$gens}];
  fint$tg = Together[fint$num/fint$den]; fint$num = Numerator[fint$tg]; fint$den = Denominator[fint$tg];
  (* the denominator: polynomial in t times a monomial in the other atoms *)
  fint$fl = FactorList[fint$den];
  Do[Which[
      FreeQ[fint$f[[1]], Alternatives @@ Join[fint$others, fint$gens[[All, 1]], {fintnone}]], fint$dent = fint$dent fint$f[[1]]^fint$f[[2]],
      MemberQ[fint$others, fint$f[[1]]], AppendTo[fint$mono, {fint$f[[1]], -fint$f[[2]]}],
      True, fint$drest = fint$drest fint$f[[1]]^fint$f[[2]]],          (* a sum with other atoms: kept as a denominator *)
    {fint$f, fint$fl}];
  fint$syms = Join[fint$gens[[All, 1]], fint$others];
  fint$num = Expand[fint$num];
  fint$rulesC = If[fint$syms === {}, {{} -> fint$num}, CoefficientRules[fint$num, fint$syms]];
  fint$out = Table[
    Module[{R = Together[Last[fint$r]/fint$dent], fint$pw},
      fint$pw = DeleteCases[Transpose[{fint$syms, First[fint$r]}], {_, 0}];
      fint$pw = Join[fint$pw, fint$mono];
      If[PossibleZeroQ[R], Nothing, {Numerator[R], Denominator[R], fint$pw}]],
    {fint$r, fint$rulesC}];
  If[!AllTrue[fint$out, PolynomialQ[#[[1]], fint$t] && PolynomialQ[#[[2]], fint$t] &],
    Message[FrobInt::normal, F]; Throw[$Failed, finttag]];
  If[fint$drest === 1, Return[fint$out]];
  (* quotient of two sums: numerator terms / denominator terms *)
  fint$dout = Table[{Last[fint$r], 1, DeleteCases[Transpose[{fint$syms, First[fint$r]}], {_, 0}]},
     {fint$r, CoefficientRules[Expand[fint$drest], fint$syms]}];
  If[!AllTrue[fint$dout, PolynomialQ[#[[1]], fint$t] &],
    Message[FrobInt::normal, F]; Throw[$Failed, finttag]];
  fintQuot[fint$out, fint$dout]];

(* ---------- numbers and polynomials as engine tokens ---------------------- *)

fintDec[fint$x_, fint$prec_] := Module[{fint$xr = If[Precision[fint$x] === Infinity, N[fint$x, fint$prec], SetPrecision[fint$x, fint$prec]], fint$d, fint$e},
  If[fint$xr == 0, Return["0"]];
  {fint$d, fint$e} = RealDigits[fint$xr, 10, fint$prec];
  StringJoin[If[fint$xr < 0, "-", ""], "0.", ToString /@ fint$d, "e", ToString[fint$e]]];
fintReal[fint$c_, fint$prec_] := Which[
  IntegerQ[fint$c], ToString[fint$c],
  Head[fint$c] === Rational, ToString[Numerator[fint$c]] <> "/" <> ToString[Denominator[fint$c]],
  True, fintDec[fint$c, fint$prec]];
fintNum[fint$c_, fint$prec_] := If[TrueQ[Im[fint$c] == 0], fintReal[Re[fint$c], fint$prec],
   fintReal[Re[fint$c], fint$prec] <> "," <> fintReal[Im[fint$c], fint$prec]];
fintPoly[fint$p_, fint$t_, fint$prec_] := Module[{fint$cl = CoefficientList[fint$p, fint$t]},
  If[fint$cl === {}, fint$cl = {0}];
  StringRiffle[Join[{ToString[Length[fint$cl] - 1]}, fintNum[#, fint$prec] & /@ fint$cl], " "]];
fintPolyF[fint$p_, fint$t_, fint$prec_] := Module[{fint$fl},
  fint$fl = If[Precision[fint$p] === Infinity,
     Quiet@Check[FactorSquareFreeList[fint$p], {{fint$p, 1}}], {{fint$p, 1}}];
  fint$fl = Select[fint$fl, !(FreeQ[#[[1]], fint$t] && #[[1]] === 1) &];
  If[fint$fl === {}, fint$fl = {{1, 1}}];
  StringRiffle[Join[{ToString[Length[fint$fl]]},
     Flatten[{ToString[#[[2]]], fintPoly[#[[1]], fint$t, fint$prec]} & /@ fint$fl]], " "]];
fintPathTok[fint$z_DirectedInfinity, fint$prec_] := "inf:" <> fintNum[First[fint$z], fint$prec];
fintPathTok[fint$z_, fint$prec_] := fintNum[fint$z, fint$prec];

(* ---------- engine process ------------------------------------------------ *)

fintStart[] := If[$FrobIntProc === None || ProcessStatus[$FrobIntProc] =!= "Running",
   $FrobIntProc = Quiet@Check[StartProcess[{$FrobIntPython, "-u", $FrobIntEngine}], $Failed];
   If[$FrobIntProc === $Failed, $FrobIntProc = None;
     Message[FrobInt::start, $FrobIntPython]]];
FrobIntQuit[] := (If[$FrobIntProc =!= None, Quiet[WriteLine[$FrobIntProc, "QUIT"];
     KillProcess[$FrobIntProc]]]; $FrobIntProc = None;);

fintAsk[fint$req_String] := Module[{fint$lines = {}, fint$l},
  fintStart[];
  If[$FrobIntProc === None, Return[$Failed]];
  WriteLine[$FrobIntProc, fint$req <> "\nEND"];
  While[True,
    fint$l = ReadLine[$FrobIntProc];
    If[fint$l === EndOfFile, Return[$Failed]];
    If[fint$l === "DONE", Break[]];
    AppendTo[fint$lines, fint$l]];
  fint$lines];

fintParse[fint$s_String, fint$digits_] := If[fint$s === "0", 0,
   SetPrecision[ToExpression[StringReplace[fint$s, "e" -> "*^"]], fint$digits + 5]];

(* ---------- one straight piece: kernels in one variable t -----------------
   pre   : letters in inert form {type, expr}
   col   : result of fintCollect
   sub   : rules vars -> functions of t (empty in one variable), dvars = d vars/dt
   path  : points in t
   init, logs : values of the states / of the logarithms of the bases at the first point, or None
   Returns <|"values" -> matrix (point x state), "logs" -> list or None, ...|>          *)
fintLeg[fint$pre_, fint$col_, fint$sub_, fint$dvars_, fint$t_, fint$path_, fint$rows_, fint$init_, fint$logs_, fint$alg_, fint$opts_, fint$extra_ : {}] := Module[
  {fint$digits, fint$prec, fint$basesT, fint$gens, fint$gensR, fint$ws, fint$odes = {}, fint$hd = {}, fint$rulesAtoms, fint$kers, fint$totalD, fint$others,
   fint$terms, fint$symInfo, fint$sing, fint$t0, fint$t1, fint$base0, fint$ptH, fint$holvals, fint$req, fint$ans, fint$n, fint$m, fint$vals, fint$err, fint$nl, fint$lg, fint$pos,
   fint$nspec, fint$algT, fint$algData, fint$nh, fint$hl, fint$endreg, fint$tm0 = AbsoluteTime[]},
  fint$digits = "Digits" /. fint$opts; fint$prec = fint$digits + 30;
  fint$basesT = Expand[fint$col["bases"] /. fint$sub];
  fint$gens = {#[[1]], #[[2]], fint$basesT[[#[[3]]]]} & /@ fint$col["gens"];
  fint$ws = fint$col["ws"];
  (* algebraic functions: relation on this line, equation, derivatives *)
  fint$algT = {#[[1]], Expand[#[[2]] /. fint$sub], #[[3]]} & /@ fint$alg;
  fint$algData = fintAlgODE[#[[2]], #[[1]], fint$t] & /@ fint$algT;
  fint$gensR = Join[{#[[1]], #[[1]]^#[[2]] - #[[3]]} & /@ fint$gens, {#[[1]], #[[2]]} & /@ fint$algT];
  (* holonomic atoms on this line: equation, symbols for the derivatives *)
  Do[With[{fint$at = fint$col["hols"][[fint$a]] /. fint$sub},
      AppendTo[fint$odes, fintODE[fint$at, fint$t]];
      AppendTo[fint$hd, Join[{fint$col["hs"][[fint$a]]}, Table[Unique["h"], {Length[Last[fint$odes]] - 2}]]]],
    {fint$a, Length[fint$col["hols"]]}];
  fint$rulesAtoms = fint$col["rules"];
  fint$totalD[F_] := D[F, fint$t] +
     Sum[D[F, fint$g[[1]]] fint$g[[1]] D[fint$g[[3]], fint$t]/(fint$g[[2]] fint$g[[3]]), {fint$g, fint$gens}] +
     Sum[D[F, fint$w[[1]]] fint$w[[1]] fint$w[[3]] D[fint$basesT[[fint$w[[2]]]], fint$t]/fint$basesT[[fint$w[[2]]]], {fint$w, fint$ws}] +
     Sum[With[{fint$r = Length[fint$odes[[fint$a]]] - 1},
        Sum[D[F, fint$hd[[fint$a, fint$d + 1]]] If[fint$d + 1 < fint$r, fint$hd[[fint$a, fint$d + 2]],
            -Sum[fint$odes[[fint$a, fint$i + 1]] fint$hd[[fint$a, fint$i + 1]], {fint$i, 0, fint$r - 1}]/fint$odes[[fint$a, fint$r + 1]]], {fint$d, 0, fint$r - 1}]],
       {fint$a, Length[fint$odes]}] +
     Sum[D[F, fint$algT[[fint$a, 1]]] fint$algData[[fint$a, 3]], {fint$a, Length[fint$algT]}];
  fint$kers = Table[
    Switch[fint$p[[1]],
      "ker", (fint$p[[2]] /. fint$rulesAtoms) /. fint$sub,
      "form", ((fint$p[[2]] /. fint$rulesAtoms) /. fint$sub) . fint$dvars,
      "dlog", With[{F = (fint$p[[2]] /. fint$rulesAtoms) /. fint$sub}, Together[fint$totalD[F]/F]]],
    {fint$p, fint$pre}];
  fint$others = Join[fint$ws[[All, 1]], Flatten[fint$hd], fint$extra[[All, 1]]];
  fint$terms = fintNormalOne[#, fint$t, fint$gensR, fint$others] & /@ fint$kers;
  fint$nspec = Length[fint$odes];
  fint$odes = Join[fint$odes, fint$algData[[All, 1]], fint$extra[[All, 2]]];
  (* symbol -> engine data *)
  fint$symInfo = Association[Join[
     (#[[1]] -> {"p", #[[3]], #[[2]]}) & /@ fint$col["gens"],
     (#[[1]] -> {"w", #[[2]], #[[3]]}) & /@ fint$ws,
     Flatten[Table[fint$hd[[fint$a, fint$d + 1]] -> {"h", fint$a, fint$d}, {fint$a, Length[fint$hd]}, {fint$d, 0, Length[fint$hd[[fint$a]]] - 1}]],
     Table[fint$algT[[fint$a, 1]] -> {"h", fint$nspec + fint$a, 0}, {fint$a, Length[fint$algT]}],
     Table[fint$extra[[fint$a, 1]] -> {"h", fint$nspec + Length[fint$algT] + fint$a, 0}, {fint$a, Length[fint$extra]}]]];
  (* base point, and the point where the holonomic functions are evaluated *)
  fint$t0 = First[fint$path]; fint$t1 = If[Length[fint$path] > 1, fint$path[[2]], fint$t0 + 1];
  fint$ptH = fint$t0;
  If[fint$odes =!= {},
    fint$sing = DeleteDuplicates[Flatten[
        (fint$t /. NSolve[# == 0, fint$t, WorkingPrecision -> 30]) & /@
          Select[Join[fint$basesT, Flatten[(fint$terms /. fintQuot[fint$x_, fint$y_] :> Join[fint$x, fint$y])[[All, All, 2]]],
             fint$odes[[All, -1]]], !FreeQ[#, fint$t] &]],
       Abs[#1 - #2] < 10^-15 &];
    fint$base0 = AnyTrue[fint$sing, Abs[# - fint$t0] < 10^-18 (1 + Abs[fint$t0]) &];
    If[fint$base0,
      With[{fint$rho = Min[Join[{1}, Abs[# - fint$t0] & /@ Select[fint$sing, Abs[# - fint$t0] > 10^-18 (1 + Abs[fint$t0]) &]]],
            fint$dir = If[Head[fint$t1] === DirectedInfinity, First[fint$t1]/Abs[First[fint$t1]], (fint$t1 - fint$t0)],
            fint$len = If[Head[fint$t1] === DirectedInfinity, 1, Abs[fint$t1 - fint$t0]]},
        With[{fint$mu = N[Min[1/2, fint$rho/(8 fint$len)]]}, fint$ptH = fint$t0 + fint$dir Rationalize[fint$mu, fint$mu/20]]]]];
  fint$holvals = Join[
    Table[With[{fint$at = fint$col["hols"][[fint$a]] /. fint$sub},
      Table[N[D[fint$at, {fint$t, fint$i}] /. fint$t -> fint$ptH, fint$prec], {fint$i, 0, Length[fint$odes[[fint$a]]] - 2}]], {fint$a, fint$nspec}],
    (* algebraic functions: the root nearest to the given value, followed from the base point *)
    Table[Module[{fint$u = fint$algT[[fint$a, 1]], fint$rel = fint$algT[[fint$a, 2]], fint$pick, fint$u0, fint$uH},
       fint$pick[fint$pt_, fint$near_] := First[SortBy[fint$u /. NSolve[(fint$rel /. fint$t -> fint$pt) == 0, fint$u, WorkingPrecision -> fint$prec],
           Abs[# - fint$near] &]];
       fint$u0 = fint$pick[fint$t0, fint$algT[[fint$a, 3]]];
       fint$uH = If[fint$ptH === fint$t0, fint$u0, fint$pick[fint$ptH, fint$u0]];
       Table[N[(fint$algData[[fint$a, 2, fint$i + 1]] /. fint$t -> fint$ptH) /. fint$u -> fint$uH, fint$prec], {fint$i, 0, Length[fint$odes[[fint$nspec + fint$a]]] - 2}]],
      {fint$a, Length[fint$algT]}],
    fint$extra[[All, 3]]];
  If[fint$extra =!= {} && fint$ptH =!= fint$t0, Message[FrobInt::base]; Throw[$Failed, finttag]];
  fint$req = StringRiffle[Flatten[{
     "digits " <> ToString[fint$digits] <> " theta " <> fintDec["StepRatio" /. fint$opts, 6] <>
       " bow " <> ToLowerCase["Bow" /. fint$opts] <> " guard " <> ToString["GuardBits" /. fint$opts],
     "nrad " <> ToString[Length[fint$basesT]],
     fintPolyF[#, fint$t, fint$prec] & /@ fint$basesT,
     If[fint$odes === {}, {},
       {"nhol " <> ToString[Length[fint$odes]],
        Table[StringRiffle[Flatten[{ToString[Length[fint$odes[[fint$a]]] - 1],
             fintPoly[#, fint$t, fint$prec] & /@ fint$odes[[fint$a]], fintNum[fint$ptH, fint$prec],
             fintNum[#, fint$prec] & /@ fint$holvals[[fint$a]]}], " "], {fint$a, Length[fint$odes]}]}],
     "nlet " <> ToString[Length[fint$terms]],
     Table[With[{fint$tstr = Function[fint$tm, Module[{fint$pw, fint$hw},
           fint$pw = Join[
              Cases[fint$tm[[3]], {fint$s_, fint$k_} /; fint$symInfo[fint$s][[1]] === "p" :> {fint$symInfo[fint$s][[2]] - 1, fint$k/fint$symInfo[fint$s][[3]]}],
              Cases[fint$tm[[3]], {fint$s_, fint$k_} /; fint$symInfo[fint$s][[1]] === "w" :> {fint$symInfo[fint$s][[2]] - 1, fint$k fint$symInfo[fint$s][[3]]}]];
           fint$hw = Cases[fint$tm[[3]], {fint$s_, fint$k_} /; fint$symInfo[fint$s][[1]] === "h" :> {fint$symInfo[fint$s][[2]] - 1, fint$symInfo[fint$s][[3]], fint$k}];
           StringRiffle[Flatten[{"1", fintPoly[fint$tm[[1]], fint$t, fint$prec], fintPolyF[fint$tm[[2]], fint$t, fint$prec],
              ToString[Length[fint$pw]], {ToString[#[[1]]], fintNum[#[[2]], fint$prec]} & /@ fint$pw,
              ToString[Length[fint$hw]], Map[ToString, fint$hw, {2}]}], " "]]]},
        If[Head[fint$tl] === fintQuot,
          {ToString[Length[fint$tl[[1]]]], fint$tstr /@ fint$tl[[1]], ToString[Length[fint$tl[[2]]]], fint$tstr /@ fint$tl[[2]]},
          {ToString[Length[fint$tl]], fint$tstr /@ fint$tl, "0"}]], {fint$tl, fint$terms}],
     "nstate " <> ToString[Length[fint$rows]],
     Table[StringRiffle[Flatten[{ToString[Length[fint$r]],
          Table[{ToString[fint$e[[1]]], ToString[Length[fint$e[[2]]]],
             Table[{ToString[fint$c[[1]]], fintNum[fint$c[[2]], fint$prec]}, {fint$c, fint$e[[2]]}]}, {fint$e, fint$r}]}], " "], {fint$r, fint$rows}],
     "npath " <> ToString[Length[fint$path]] <> " " <> StringRiffle[fintPathTok[#, fint$prec] & /@ fint$path, " "],
     If[fint$init === None, {},
       "ninit " <> ToString[Length[fint$init]] <> " " <> StringRiffle[fintNum[#, fint$prec] & /@ fint$init, " "]],
     If[fint$logs === None || fint$logs === {}, {},
       "nlogs " <> ToString[Length[fint$logs]] <> " " <> StringRiffle[fintNum[#, fint$prec + 10] & /@ fint$logs, " "]],
     If[IntegerQ[$fintSeries], "nseries " <> ToString[$fintSeries], {}]}], "\n"];
  If[TrueQ[$fintCompile], Throw[fint$req, fintCompileTag]];
  fint$ans = fintAsk[fint$req];
  If[fint$ans === $Failed, Throw[$Failed, finttag]];
  If[StringStartsQ[First[fint$ans], "FAIL"], Message[FrobInt::engine, First[fint$ans]]; Throw[$Failed, finttag]];
  {fint$n, fint$m} = ToExpression /@ Rest[StringSplit[First[fint$ans]]];
  fint$vals = Table[Module[{fint$q = StringSplit[fint$ans[[1 + fint$i]]]},
      fintParse[fint$q[[1]], fint$digits] + I fintParse[fint$q[[2]], fint$digits]], {fint$i, fint$n fint$m}];
  fint$err = ToExpression[StringDrop[fint$ans[[fint$n fint$m + 2]], 4]];
  fint$endreg = ToExpression[StringDrop[fint$ans[[fint$n fint$m + 4]], 7]] == 1;
  fint$pos = fint$n fint$m + 5;
  fint$nl = ToExpression[StringDrop[fint$ans[[fint$pos]], 5]];
  fint$lg = If[!fint$endreg, None, Table[Module[{fint$q = StringSplit[fint$ans[[fint$pos + fint$i]]]},
       fintParse[fint$q[[1]], fint$digits + 10] + I fintParse[fint$q[[2]], fint$digits + 10]], {fint$i, fint$nl}]];
  fint$pos = fint$pos + fint$nl + 1;
  fint$nh = ToExpression[StringDrop[fint$ans[[fint$pos]], 4]];
  fint$hl = Table[Module[{fint$q = StringSplit[fint$ans[[fint$pos + fint$i]]]},
      fintParse[fint$q[[1]], fint$digits + 10] + I fintParse[fint$q[[2]], fint$digits + 10]], {fint$i, fint$nh}];
  (* the local series at the end of the path, if it was asked for *)
  fint$pos = fint$pos + fint$nh + 1;
  If[IntegerQ[$fintSeries] && Length[fint$ans] >= fint$pos && StringStartsQ[fint$ans[[fint$pos]], "SERIES"],
    Module[{fint$hd = StringSplit[fint$ans[[fint$pos]]], fint$p = fint$pos + 1, fint$ser = {}, fint$m, fint$num},
      fint$num[fint$x_] := If[StringContainsQ[fint$x, "/"], ToExpression[fint$x], fintParse[fint$x, fint$digits]];
      Do[fint$m = ToExpression[StringDrop[fint$ans[[fint$p]], 6]];
        AppendTo[fint$ser, Table[With[{fint$w = StringSplit[fint$ans[[fint$p + fint$i]]]},
            {fint$num[fint$w[[1]]] + I fint$num[fint$w[[2]]], ToExpression[fint$w[[3]]], fintParse[fint$w[[4]], fint$digits] + I fintParse[fint$w[[5]], fint$digits]}],
          {fint$i, fint$m}]];
        fint$p += fint$m + 1, {ToExpression[fint$hd[[3]]]}];
      $fintSeriesOut = {fint$hd[[2]], fint$ser}]];
  <|"values" -> Partition[fint$vals, fint$n], "logs" -> fint$lg, "hol" -> fint$hl, "nspec" -> fint$nspec, "err" -> fint$err,
    "steps" -> ToExpression[StringDrop[fint$ans[[fint$n fint$m + 3]], 6]], "time" -> AbsoluteTime[] - fint$tm0|>];

(* ---------- the whole path -------------------------------------------------
   spec = {t, t0, t1, ...}  or  {{x, y, ...}, P0, P1, ...}.  Returns matrix (point x state). *)
fintRun[fint$lets_List, fint$rows_List, fint$spec_List, fint$init_, fint$opts_List] := Catch[Module[
  {fint$vars, fint$pts, fint$pre, fint$col, fint$res, fint$tau, fint$out, fint$cur, fint$lg, fint$alg, fint$errs = {}, fint$steps = 0, fint$tm0 = AbsoluteTime[]},
  If[ListQ[First[fint$spec]],
    fint$vars = First[fint$spec]; fint$pts = Rest[fint$spec],
    fint$vars = {First[fint$spec]}; fint$pts = Flatten[Rest[fint$spec]]];
  fint$pre = fintPre[#, fint$vars] & /@ fint$lets;
  fint$col = fintCollect[fint$pre];
  fint$alg = {#[[1]], #[[2, 1]], #[[2, 2]]} & /@ ("Algebraic" /. fint$opts);
  If[Length[fint$vars] == 1,
    fint$res = fintLeg[fint$pre, fint$col, {}, {1}, First[fint$vars], fint$pts, fint$rows, fint$init, None, fint$alg, fint$opts];
    fint$out = fint$res["values"]; fint$errs = {fint$res["err"]}; fint$steps = fint$res["steps"],
    (* several variables: one engine call per straight line *)
    fint$tau = finttau; fint$cur = fint$init; fint$lg = None; fint$out = {};
    Do[
      With[{fint$a = fint$pts[[fint$k]], fint$b = fint$pts[[fint$k + 1]]},
        If[fint$k > 1 && fint$lg === None,
          Message[FrobInt::corner]; Throw[$Failed, finttag]];
        fint$res = fintLeg[fint$pre, fint$col, Thread[fint$vars -> fint$a + fint$tau (fint$b - fint$a)], fint$b - fint$a, fint$tau, {0, 1}, fint$rows,
           fint$cur, fint$lg, fint$alg, fint$opts];
        (* the algebraic functions at the corner select their roots on the next line *)
        If[fint$alg =!= {} && fint$res["hol"] =!= {},
          fint$alg = Table[{fint$alg[[fint$q, 1]], fint$alg[[fint$q, 2]], fint$res["hol"][[fint$res["nspec"] + fint$q]]}, {fint$q, Length[fint$alg]}]];
        If[fint$k == 1, AppendTo[fint$out, First[fint$res["values"]]]];
        AppendTo[fint$out, Last[fint$res["values"]]];
        fint$cur = Last[fint$res["values"]]; fint$lg = fint$res["logs"];
        AppendTo[fint$errs, fint$res["err"]]; fint$steps += fint$res["steps"]],
      {fint$k, Length[fint$pts] - 1}]];
  $FrobIntLast = <|"Log10Error" -> Max[fint$errs], "Steps" -> fint$steps,
     "Time" -> AbsoluteTime[] - fint$tm0, "States" -> Length[fint$rows], "Digits" -> ("Digits" /. fint$opts)|>;
  fint$out], finttag];

(* ---------- public evaluation --------------------------------------------- *)

Options[FrobInt] = {"Digits" -> 30, "Bow" -> "Below", "StepRatio" -> 1/4, "GuardBits" -> 64,
   "AllPoints" -> False, "Algebraic" -> {}};

(* FrobInt evaluates when nothing symbolic is left: the points of the path are numbers and the
   letters contain no symbols other than the variables (and the declared algebraic functions).
   Otherwise the expression stays as it is and stands for the function. *)
fintPointQ[fint$z_] := NumericQ[fint$z] || MatchQ[fint$z, DirectedInfinity[_?NumericQ]];
fintReadyQ[fint$words_List, fint$spec_List, fint$opts_List] := Module[{fint$multi, fint$vars, fint$pts, fint$alg, fint$syms},
  If[Length[fint$spec] < 3, Return[False]];
  fint$multi = ListQ[First[fint$spec]];
  fint$vars = If[fint$multi, First[fint$spec], {First[fint$spec]}];
  fint$pts = Rest[fint$spec];
  If[!AllTrue[fint$vars, Head[#] === Symbol &], Return[False]];
  If[fint$multi,
    If[!AllTrue[fint$pts, ListQ[#] && Length[#] == Length[fint$vars] && AllTrue[#, NumericQ] &], Return[False]],
    If[!AllTrue[Flatten[fint$pts], fintPointQ], Return[False]]];
  fint$alg = "Algebraic" /. Flatten[fint$opts] /. "Algebraic" -> {};
  fint$syms = DeleteDuplicates[Cases[{fint$words, fint$alg},
     fint$x_Symbol /; !NumericQ[fint$x] && Context[fint$x] =!= "System`", {0, Infinity}]];
  SubsetQ[Join[fint$vars, Cases[fint$alg, (fint$u_ -> _) :> fint$u]], fint$syms]];

FrobInt[{}, _List, OptionsPattern[]] := 1;

FrobInt[fint$word_List, fint$spec_List, fint$opts : OptionsPattern[]] /;
    (FreeQ[fint$word, _List, {1}] && !TrueQ[$fintHold] && fintReadyQ[{fint$word}, fint$spec, {fint$opts}]) :=
  Module[{fint$r = FrobInt[{fint$word}, fint$spec, fint$opts]},
    If[fint$r === $Failed, $Failed, If[TrueQ[OptionValue["AllPoints"]], fint$r[[All, 1]], First[fint$r]]]];

fintWordRows[fint$words_List] := Module[
  {fint$lets, fint$states, fint$rows, fint$idx, fint$suf, fint$letIdx},
  fint$lets = DeleteDuplicates[Flatten[fint$words, 1]];
  fint$letIdx = AssociationThread[fint$lets -> Range[0, Length[fint$lets] - 1]];
  (* states = distinct suffixes of the words; state 0 = the empty word *)
  fint$states = <|{} -> 0|>; fint$rows = {{}};
  fint$idx = Table[
    Do[fint$suf = Take[fint$w, -fint$k];
      If[!KeyExistsQ[fint$states, fint$suf],
        fint$states[fint$suf] = Length[fint$rows];
        AppendTo[fint$rows, {{fint$letIdx[First[fint$suf]], {{fint$states[Rest[fint$suf]], 1}}}}]],
      {fint$k, Length[fint$w]}];
    fint$states[fint$w], {fint$w, fint$words}];
  {fint$lets, fint$rows, fint$idx}];

FrobInt[fint$words : {__List}, fint$spec_List, fint$opts : OptionsPattern[]] /;
    (!TrueQ[$fintHold] && fintReadyQ[fint$words, fint$spec, {fint$opts}]) := Module[
  {fint$lets, fint$rows, fint$idx, fint$res},
  {fint$lets, fint$rows, fint$idx} = fintWordRows[fint$words];
  fint$res = fintRun[fint$lets, fint$rows, fint$spec, None, Join[{fint$opts}, Options[FrobInt]]];
  If[fint$res === $Failed, Return[$Failed]];
  If[TrueQ[OptionValue["AllPoints"]], fint$res[[All, fint$idx + 1]], Last[fint$res][[fint$idx + 1]]]];

(* ---------- systems -------------------------------------------------------
   dg = eps Sum_l M_l omega_l g,   g = Sum_k eps^k g_k,   g = g0 at the base point.
   FrobIntSystem[{M1, M2, ...}, {letter1, letter2, ...}, g0, spec, "Order" -> n]
   returns {g_0, ..., g_n} at the end of the path.  g0 is a vector (eps^0) or a list of vectors
   {g0_0, g0_1, ...}.  At a singular base point g0 are the constants of the regularised solution. *)
Options[FrobIntSystem] = Join[Options[FrobInt], {"Order" -> 4}];
FrobIntSystem[fint$mats_List, fint$lets_List, fint$g0_List, fint$spec_List, fint$opts : OptionsPattern[]] := Module[
  {fint$dim = Length[First[fint$mats]], fint$ord = OptionValue["Order"], fint$g0l, fint$rows, fint$init, fint$res},
  fint$g0l = If[VectorQ[fint$g0, !ListQ[#] &], {fint$g0}, fint$g0];
  fint$g0l = PadRight[fint$g0l, fint$ord + 1, {ConstantArray[0, fint$dim]}];
  fint$init = Flatten[fint$g0l];
  fint$rows = Join[ConstantArray[{}, fint$dim],
    Flatten[Table[
       DeleteCases[Table[
          With[{fint$cb = DeleteCases[Table[If[PossibleZeroQ[fint$mats[[fint$l, fint$a, fint$b]]], Nothing,
                 {(fint$k - 1) fint$dim + fint$b - 1, fint$mats[[fint$l, fint$a, fint$b]]}], {fint$b, fint$dim}], Nothing]},
            If[fint$cb === {}, Nothing, {fint$l - 1, fint$cb}]], {fint$l, Length[fint$mats]}], Nothing],
       {fint$k, 1, fint$ord}, {fint$a, fint$dim}], 1]];
  fint$res = fintRun[fint$lets, fint$rows, fint$spec, fint$init, Join[{fint$opts}, Options[FrobIntSystem]]];
  If[fint$res === $Failed, Return[$Failed]];
  If[TrueQ[OptionValue["AllPoints"]], Partition[#, fint$dim] & /@ fint$res, Partition[Last[fint$res], fint$dim]]];

(* ---------- systems with a non-trivial part at eps = 0 ---------------------
   dg = A(vars, eps) g,   A polynomial in eps:  A = A_0 + eps A_1 + ...
   A_0 may be any matrix of rational functions (periods of elliptic curves and beyond appear as
   its solutions); A_1, A_2, ... may also contain roots and holonomic functions.
   FrobIntSolve[A, eps, g0, {t, t0, t1}, "Order" -> n]                  one variable
   FrobIntSolve[{Ax, Ay, ...}, eps, g0, {{x, y, ...}, P0, P1, ...}]     dg = (Ax dx + Ay dy + ...) g
   returns {g_0, ..., g_n} at the end of the path, g = Sum eps^k g_k, g = g0 at the base point.
   Method: g = Phi h with Phi' = A_0 Phi, Phi = 1 at the base point; the entries of Phi are
   kernels defined by their differential equations, and h solves a nilpotent system. *)
Options[FrobIntSolve] = Join[Options[FrobInt], {"Order" -> 4}];

(* differential equation of the component i of the solutions of W' = A0 W:
   {P0, ..., Pm} and the row vectors c_k with w_i^(k) = c_k . W *)
fintCompODE[A0_, fint$i_, fint$t_] := Module[{fint$r = Length[A0], fint$cs, fint$m = 1, fint$ns = {}, fint$a, fint$den},
  fint$cs = {UnitVector[fint$r, fint$i]};
  While[fint$m <= fint$r,
    AppendTo[fint$cs, Together[D[Last[fint$cs], fint$t] + Last[fint$cs] . A0]];
    fint$ns = NullSpace[Transpose[fint$cs]];
    If[fint$ns =!= {}, Break[]]; fint$m++];
  fint$a = Together[First[fint$ns]];
  fint$den = PolynomialLCM @@ Denominator[fint$a];
  {Expand[Together[fint$a fint$den]], fint$cs}];

FrobIntSolve[A_, fint$eps_Symbol, fint$g0_List, fint$spec_List, fint$opts : OptionsPattern[]] := Catch[Module[
  {fint$vars, fint$pts, fint$multi, fint$ord = OptionValue["Order"], fint$optl, fint$r, fint$g0l, fint$cur, fint$lg = None, fint$out = {}, fint$tau, fint$t,
   fint$errs = {}, fint$steps = 0, fint$tm0 = AbsoluteTime[], fint$alg},
  fint$optl = Join[{fint$opts}, Options[FrobIntSolve]];
  fint$multi = ListQ[First[fint$spec]];
  If[fint$multi, fint$vars = First[fint$spec]; fint$pts = Rest[fint$spec], fint$vars = {First[fint$spec]}; fint$pts = Flatten[Rest[fint$spec]]];
  fint$r = Length[If[fint$multi, First[A], A]];
  fint$g0l = If[VectorQ[fint$g0, !ListQ[#] &], {fint$g0}, fint$g0];
  fint$cur = PadRight[fint$g0l, fint$ord + 1, {ConstantArray[0, fint$r]}];      (* orders x components *)
  fint$alg = {#[[1]], #[[2, 1]], #[[2, 2]]} & /@ ("Algebraic" /. fint$optl);
  If[!fint$multi && Length[fint$pts] > 2, fint$pts = fint$pts];
  Do[
    Module[{fint$a = fint$pts[[fint$k]], fint$b = fint$pts[[fint$k + 1]], fint$sub, At, Ak, A0, fint$phi, fint$del, fint$extra, fint$cods, fint$adj, Kk, fint$lets,
       fint$letIdx, fint$rows, fint$pre, fint$col, fint$res, fint$hend, fint$phiEnd, fint$trn, fint$trd, fint$tr},
      If[fint$multi,
        fint$t = finttau; fint$sub = Thread[fint$vars -> fint$a + fint$t (fint$b - fint$a)];
        At = Sum[(A[[fint$q]] /. fint$sub) (fint$b - fint$a)[[fint$q]], {fint$q, Length[fint$vars]}],
        fint$t = First[fint$vars]; fint$sub = {}; At = A];
      Ak = Table[Coefficient[At, fint$eps, fint$q], {fint$q, 0, fint$ord}];
      If[!PossibleZeroQ[Total[Flatten[At - Sum[fint$eps^fint$q Ak[[fint$q + 1]], {fint$q, 0, fint$ord}]], 2] /. fint$eps -> 0] && False, Null];
      A0 = Together[Ak[[1]]];
      If[AllTrue[Flatten[A0], PossibleZeroQ],
        (* no part at eps = 0 *)
        fint$phi = IdentityMatrix[fint$r]; fint$extra = {}; Kk = Rest[Ak],
        If[!AllTrue[Flatten[A0], PolynomialQ[Numerator[#], fint$t] && PolynomialQ[Denominator[#], fint$t] &],
          Message[FrobInt::a0]; Throw[$Failed, finttag]];
        fint$phi = Table[Unique["f"], {fint$r}, {fint$r}]; fint$del = Unique["d"];
        fint$cods = Table[fintCompODE[A0, fint$i, fint$t], {fint$i, fint$r}];
        fint$extra = Flatten[Table[
            {fint$phi[[fint$i, fint$j]], fint$cods[[fint$i, 1]],
             Table[(fint$cods[[fint$i, 2, fint$q]] /. fint$t -> If[fint$multi, 0, fint$a])[[fint$j]], {fint$q, Length[fint$cods[[fint$i, 1]]] - 1}]},
            {fint$i, fint$r}, {fint$j, fint$r}], 1];
        fint$tr = Together[Tr[A0]]; fint$trn = Numerator[fint$tr]; fint$trd = Denominator[fint$tr];
        AppendTo[fint$extra, {fint$del, {-fint$trn, fint$trd}, {1}}];
        fint$adj = Table[(-1)^(fint$i + fint$j) Det[Drop[fint$phi, {fint$j}, {fint$i}]], {fint$i, fint$r}, {fint$j, fint$r}];
        If[fint$r == 1, fint$adj = {{1}}];
        Kk = Table[Expand[fint$adj . Ak[[fint$q + 1]] . fint$phi]/fint$del, {fint$q, 1, fint$ord}]];
      (* letters: the non-zero entries of the kernels K_q *)
      fint$lets = {}; fint$letIdx = <||>;
      fint$rows = Join[ConstantArray[{}, fint$r],
        Flatten[Table[
           DeleteCases[Flatten[Table[
              If[fint$n - fint$q < 0 || PossibleZeroQ[Kk[[fint$q, fint$aa, fint$bb]]], Nothing,
                With[{fint$key = {fint$q, fint$aa, fint$bb}},
                  If[!KeyExistsQ[fint$letIdx, fint$key], fint$letIdx[fint$key] = Length[fint$lets]; AppendTo[fint$lets, Kk[[fint$q, fint$aa, fint$bb]]]];
                  {fint$letIdx[fint$key], {{(fint$n - fint$q) fint$r + fint$bb - 1, 1}}}]],
              {fint$q, 1, fint$n}, {fint$bb, fint$r}], 1], Nothing],
           {fint$n, 1, fint$ord}, {fint$aa, fint$r}], 1]];
      (* kernels are already functions of the line variable: one-variable letters *)
      fint$pre = {"ker", fintinert[#, {fint$t}]} & /@ fint$lets;
      fint$col = fintCollect[fint$pre];
      If[fint$k > 1 && fint$lg === None, Message[FrobInt::corner]; Throw[$Failed, finttag]];
      fint$res = fintLeg[fint$pre, fint$col, {}, {1}, fint$t, If[fint$multi, {0, 1}, {fint$a, fint$b}], fint$rows, Flatten[fint$cur],
         If[fint$multi, fint$lg, None], {}, fint$optl, fint$extra];
      fint$hend = Partition[Last[fint$res["values"]], fint$r];
      If[fint$extra === {}, fint$phiEnd = IdentityMatrix[fint$r],
        fint$phiEnd = Partition[fint$res["hol"][[fint$res["nspec"] + 1 ;; fint$res["nspec"] + fint$r^2]], fint$r]];
      fint$cur = (fint$phiEnd . #) & /@ fint$hend;
      fint$lg = fint$res["logs"];
      AppendTo[fint$out, fint$cur]; AppendTo[fint$errs, fint$res["err"]]; fint$steps += fint$res["steps"]],
    {fint$k, Length[fint$pts] - 1}];
  $FrobIntLast = <|"Log10Error" -> Max[fint$errs], "Steps" -> fint$steps, "Time" -> AbsoluteTime[] - fint$tm0,
     "Digits" -> ("Digits" /. fint$optl)|>;
  If[TrueQ[OptionValue["AllPoints"]], fint$out, Last[fint$out]]], finttag];

FrobIntInfo[] := $FrobIntLast;

(* ---------- symbolic results ------------------------------------------------
   FrobIntN[expr, rules, opts]: the symbols of expr are replaced by the rules, then every FrobInt
   object is evaluated with the given options; objects with the same path go to the engine
   together.  Options written in an object itself ("Bow", "Algebraic") are kept.
   The first argument is held, so that FrobIntN[expression of numbers, "Digits" -> n] evaluates
   the FrobInt objects of the expression with n digits. *)
Options[FrobIntN] = Options[FrobInt];
SetAttributes[FrobIntN, HoldFirst];
fintRulesQ[fint$r_] := MatchQ[fint$r, {} | _Rule | _RuleDelayed | {(_Rule | _RuleDelayed) ..}] &&
   NoneTrue[Flatten[{fint$r}], StringQ[First[#]] &];       (* "Digits" -> n is an option, not a substitution *)
FrobIntN[fint$expr_, fint$opts___] /; MatchQ[{fint$opts}, {(_String -> _) ...}] := FrobIntN[fint$expr, {}, fint$opts];
FrobIntN[fint$expr_, fint$rules_?fintRulesQ, fint$opts : OptionsPattern[]] :=
  Module[{fint$e, fint$objs, fint$single, fint$groups, fint$vals, fint$res, fint$ok = True, fint$digits = OptionValue["Digits"], fint$given},
    fint$given = FilterRules[{fint$opts}, Options[FrobInt]];
    Block[{$fintHold = True},
      fint$e = fint$expr /. fint$rules;
      fint$e = fint$e /. FrobIntRoot[fint$p_, fint$s : {_Symbol, __}, fint$o___] /; fintReadyQ[{{sqrt[fint$p]}}, fint$s, {fint$o}] :> fintRootDef[fint$p, fint$s, fint$o];
      fint$objs = DeleteDuplicates[Cases[{fint$e}, _FrobInt, {0, Infinity}]];
      fint$objs = Select[fint$objs, Length[#] >= 2 && ListQ[#[[1]]] && ListQ[#[[2]]] &&
          fintReadyQ[If[FreeQ[#[[1]], _List, {1}], {#[[1]]}, #[[1]]], #[[2]], Drop[List @@ #, 2]] &];
      fint$single = Select[fint$objs, FreeQ[#[[1]], _List, {1}] &];
      fint$groups = GatherBy[fint$single, {#[[2]], Drop[List @@ #, 2]} &];
      fint$vals = Join[
        Flatten[Table[
          With[{fint$o = DeleteDuplicatesBy[Join[fint$given, Drop[List @@ First[fint$g], 2], {"Digits" -> fint$digits}], First]},
            With[{fint$v = Block[{$fintHold = False}, FrobInt[fint$g[[All, 1]], fint$g[[1, 2]], Sequence @@ fint$o]]},
              If[fint$v === $Failed, fint$ok = False; {}, Thread[fint$g -> fint$v]]]],
          {fint$g, fint$groups}]],
        Table[
          With[{fint$o = DeleteDuplicatesBy[Join[fint$given, Drop[List @@ fint$g, 2], {"Digits" -> fint$digits}], First]},
            fint$g -> Block[{$fintHold = False}, FrobInt[fint$g[[1]], fint$g[[2]], Sequence @@ fint$o]]],
          {fint$g, Complement[fint$objs, fint$single]}]];
      fint$res = If[fint$ok, fint$e /. Dispatch[fint$vals], $Failed]];
    If[fint$res === $Failed, $Failed, N[fint$res, fint$digits]]];

(* FrobIntRoot[p, path]: the square root of p at the end of the path, with the sign that FrobInt
   uses there: principal at the base point and continued along the path.  It is Sqrt[p] at the
   end point as long as p does not cross the negative real axis on the path. *)
fintRootDef[fint$p_, fint$s : {fint$t_Symbol, fint$t0_, __}, fint$o___] := Sqrt[fint$p /. fint$t -> fint$t0] + FrobInt[{ker[D[fint$p, fint$t]/(2 Sqrt[fint$p])]}, fint$s, fint$o];
FrobIntRoot[fint$p_, fint$s : {_Symbol, __}, fint$o___] /; (!TrueQ[$fintHold] && fintReadyQ[{{sqrt[fint$p]}}, fint$s, {fint$o}]) :=
  fintRootDef[fint$p, fint$s, fint$o];

(* derivatives of a word on a path in one variable: with respect to the end point,
   d/dx I(w1, w2, ...; t0 -> x) = k_w1(x) I(w2, ...; t0 -> x), and to the base point,
   d/dt0 I(..., wn; t0 -> x) = -k_wn(t0) I(..., w(n-1); t0 -> x) *)
fintD0Q[fint$z_] := AllTrue[Flatten[{fint$z}], # === 0 &];
fintKerEnd[fint$letter_, fint$spec : {fint$t_Symbol, __}, fint$o___] := Module[{fint$k = Catch[fintRKer[fint$letter, fint$t], fintRtag]},
  If[fint$k === $Failed, FrobIntKernel[fint$letter, fint$t] /. fint$t -> Last[fint$spec],
    (fint$k /. fint$t -> Last[fint$spec]) /. fint$g_Symbol /; KeyExistsQ[$fintRGinv, fint$g] :> FrobIntRoot[fintRUser[fint$g], fint$spec, fint$o]]];
Derivative[fint$z_List, fint$d : {0, 0 ..., 1}, ___][FrobInt][fint$word : {_, ___}, fint$spec : {fint$t_Symbol, __}, fint$o___] /;
    (fintD0Q[fint$z] && FreeQ[fint$word, _List, {1}]) :=
  fintKerEnd[First[fint$word], fint$spec, fint$o] FrobInt[Rest[fint$word], fint$spec, fint$o];
Derivative[0, fint$d : {0, 0 ..., 1}, ___][FrobIntRoot][fint$p_, fint$spec : {fint$t_Symbol, __}, fint$o___] :=
  (D[fint$p, fint$t] /. fint$t -> Last[fint$spec])/(2 FrobIntRoot[fint$p, fint$spec, fint$o]);
Derivative[0, fint$d : {0, 1, 0 ..}, ___][FrobIntRoot][fint$p_, fint$spec : {fint$t_Symbol, __}, fint$o___] /; Length[fint$d] >= 3 := 0;
Derivative[fint$z_List, fint$d : {0, 1, 0 ..}, ___][FrobInt][fint$word : {_, ___}, fint$spec : {fint$t_Symbol, __}, fint$o___] /;
    (fintD0Q[fint$z] && FreeQ[fint$word, _List, {1}] && Length[fint$d] >= 3) :=
  -(FrobIntKernel[Last[fint$word], fint$t] /. fint$t -> fint$spec[[2]]) FrobInt[Most[fint$word], fint$spec, fint$o];

(* ---------- local series ------------------------------------------------------
   FrobIntSeries[word, {t, t0, ..., c}, n]: the expansion of the word around the end point c of
   the path, with all terms up to the power n of the local variable u:
       c a regular point          u = t - c            (Taylor series)
       c a singular point         u = (t - c)/w,  w = the direction from c back along the path,
                                  so that u > 0 on the path (for a real path from the left: c - t)
       c = Infinity               u = w/t,  w = the direction of the path
   FrobIntSeries[word, {t, t0}, n]: the expansion around the base point, u = t - t0.
   The result is a sum of numbers times u^e Log[u]^j, written in the variable t. *)
Options[FrobIntSeries] = Options[FrobInt];
FrobIntSeries[fint$word_List, fint$spec : {fint$t_Symbol, fint$pts__}, fint$n_Integer?NonNegative, fint$opts : OptionsPattern[]] /;
    (FreeQ[fint$word, _List, {1}] && fint$word =!= {} && AllTrue[Flatten[{fint$pts}], fintPointQ] &&
     fintReadyQ[{fint$word}, {fint$t, 0, 1}, {fint$opts}]) := Module[
  {fint$lets, fint$letIdx, fint$rows, fint$res, fint$out, fint$terms, fint$c, fint$u, fint$dig = OptionValue["Digits"], fint$cf},
  fint$lets = DeleteDuplicates[fint$word];
  fint$letIdx = AssociationThread[fint$lets -> Range[0, Length[fint$lets] - 1]];
  fint$rows = Join[{{}}, Table[{{fint$letIdx[fint$word[[-fint$k]]], {{fint$k - 1, 1}}}}, {fint$k, Length[fint$word]}]];
  Block[{$fintSeries = fint$n, $fintSeriesOut = None},
    fint$res = fintRun[fint$lets, fint$rows, fint$spec, None, Join[{fint$opts}, Options[FrobInt]]];
    fint$out = $fintSeriesOut];
  If[fint$res === $Failed || fint$out === None, Return[$Failed]];
  fint$terms = fint$out[[2, Length[fint$word] + 1]];
  fint$c = Last[Flatten[{fint$pts}]];
  fint$u = Switch[fint$out[[1]],
    "inf", Sign[First[fint$c]]/fint$t,
    "sing", (fint$t - fint$c)/Sign[Flatten[{fint$pts}][[-2]] - fint$c],
    _, fint$t - fint$c];
  fint$cf[fint$x_] := If[Abs[Im[fint$x]] < 10^(-fint$dig) Max[Abs[fint$x], 10^(-fint$dig)], Re[fint$x], fint$x];
  Total[fint$cf[#[[3]]] fint$u^fint$cf[#[[1]]] Log[fint$u]^#[[2]] & /@ fint$terms]];

(* ---------- derivative with respect to any symbol ---------------------------
   FrobIntD[expr, y]: the end point, the base point and the letters may depend on y.
   d/dy I(k1, ..., kn) = Sum_i I(..., d k_i/dy, ...) + (dx/dy) k1(x) I(k2, ...) - (dt0/dy) kn(t0) I(..., k(n-1)).
   The new letters are not basis letters; FrobIntReduce brings the result to normal form. *)
FrobIntD::form = "The derivative of `1` is not implemented (several variables or an algebraic function).";
fintDObj[fint$obj : FrobInt[fint$word_List, fint$spec : {fint$t_Symbol, fint$t0_, ___, fint$x_}, fint$o___], fint$y_] /;
    (FreeQ[fint$word, _List, {1}] && FreeQ[{fint$o}, "Algebraic"]) := Module[{fint$n = Length[fint$word], fint$ks, fint$dk, fint$res = 0},
  If[fint$n == 0, Return[0]];
  fint$ks = FrobIntKernel[#, fint$t] & /@ fint$word;
  If[!FreeQ[fint$ks, $Failed], Message[FrobIntD::form, fint$obj]; Return[Inactive[D][fint$obj, fint$y]]];
  fint$dk = Together[D[#, fint$y]] & /@ fint$ks;
  Do[If[fint$dk[[fint$i]] =!= 0, fint$res += FrobInt[ReplacePart[fint$word, fint$i -> ker[fint$dk[[fint$i]]]], fint$spec, fint$o]], {fint$i, fint$n}];
  If[D[fint$x, fint$y] =!= 0, fint$res += D[fint$x, fint$y] fintKerEnd[First[fint$word], fint$spec, fint$o] FrobInt[Rest[fint$word], fint$spec, fint$o]];
  If[D[fint$t0, fint$y] =!= 0, fint$res -= D[fint$t0, fint$y] (fint$ks[[fint$n]] /. fint$t -> fint$t0) FrobInt[Most[fint$word], fint$spec, fint$o]];
  fint$res];
fintDObj[FrobIntRoot[fint$p_, fint$spec : {fint$t_Symbol, __, fint$x_}, fint$o___], fint$y_] :=
  D[fint$p /. fint$t -> fint$x, fint$y]/(2 FrobIntRoot[fint$p, fint$spec, fint$o]);
fintDObj[fint$obj_, fint$y_] := (Message[FrobIntD::form, fint$obj]; Inactive[D][fint$obj, fint$y]);
FrobIntD[fint$expr_, fint$y_Symbol] := Module[{fint$objs, fint$ph, fint$e1},
  fint$objs = DeleteDuplicates[Cases[{fint$expr}, _FrobInt | _FrobIntRoot, {0, Infinity}]];
  fint$objs = Select[fint$objs, !FreeQ[#, fint$y] &];
  fint$ph = Table[Unique["fintobj"], {Length[fint$objs]}];
  fint$e1 = D[fint$expr /. Thread[fint$objs -> (#[fint$y] & /@ fint$ph)], fint$y];
  fint$e1 /. Flatten[Table[{Derivative[1][fint$ph[[fint$k]]][fint$y] -> fintDObj[fint$objs[[fint$k]], fint$y], fint$ph[[fint$k]][fint$y] -> fint$objs[[fint$k]]}, {fint$k, Length[fint$objs]}]]];

(* the kernel of a letter in one variable, as an ordinary expression *)
FrobIntKernel[fint$a_, fint$t_Symbol] /; (FreeQ[fint$a, fint$t] && !NumericQ[fint$a] &&
    !MatchQ[fint$a, _sqrt | _comb | _nsqrt | _ncomb | _ker | _dlog | _form]) := 1/(fint$t - fint$a);
FrobIntKernel[fint$letter_, fint$t_Symbol] := Catch[Module[{fint$pre = fintPre[fint$letter, {fint$t}], fint$f},
   fint$f = fint$pre[[2]] /. {fintP[fint$p_, fint$e_] :> fint$p^fint$e, fintH[fint$a_] :> fint$a};
   If[fint$pre[[1]] === "dlog", D[Log[fint$f], fint$t], fint$f]], finttag];

(* ---------- constants ----------------------------------------------------------
   FrobIntRecognize[expr, {c1, c2, ...}]: an integer relation  n0 expr + n1 c1 + ... = 0.
   The relation is searched with "Digits" digits and then tested with "CheckDigits" more digits,
   for which expr and the constants are evaluated again.  The arguments are held, so that the
   FrobInt objects in them can be evaluated with the digits needed. *)
FrobIntRecognize::none = "No integer relation with these constants was found that still holds with `1` more digits.";
Options[FrobIntRecognize] = {"Digits" -> 60, "CheckDigits" -> 40};
SetAttributes[FrobIntRecognize, HoldAll];
FrobIntRecognize[fint$expr_, fint$basis_, OptionsPattern[]] := Module[
  {fint$d1 = OptionValue["Digits"], fint$d2, fint$hb, fint$nb, fint$vals, fint$rel, fint$v2, fint$resid, fint$scale, fint$cf, fint$ok},
  fint$d2 = fint$d1 + OptionValue["CheckDigits"];
  Block[{$fintHold = True},
    fint$hb = fint$basis; fint$nb = Length[fint$hb];
    fint$vals[fint$d_] := Prepend[Table[With[{fint$k = fint$k}, FrobIntN[fint$hb[[fint$k]], "Digits" -> fint$d]], {fint$k, fint$nb}],
        FrobIntN[fint$expr, "Digits" -> fint$d]];
    fint$v2 = fint$vals[fint$d1];
    If[!VectorQ[fint$v2, NumericQ], Return[$Failed, Module]];
    If[Max[Abs[Im[fint$v2]]] < 10^(-fint$d1 + 5) Max[Abs[fint$v2]], fint$v2 = Re[fint$v2]];
    fint$rel = Quiet[FindIntegerNullVector[N[fint$v2, fint$d1 - 2]]];
    If[!VectorQ[fint$rel, IntegerQ] || fint$rel[[1]] == 0,
      Message[FrobIntRecognize::none, OptionValue["CheckDigits"]]; Return[$Failed, Module]];
    fint$v2 = fint$vals[fint$d2];
    fint$scale = Max[Abs[fint$rel fint$v2]];
    fint$resid = Abs[fint$rel . fint$v2]/fint$scale;
    fint$ok = TrueQ[fint$resid < 10^(-(fint$d1 + Floor[OptionValue["CheckDigits"]/2]))];
    (* a relation that does not survive the additional digits is an accident of the search *)
    If[!fint$ok, Message[FrobIntRecognize::none, OptionValue["CheckDigits"]]; Return[$Failed, Module]];
    fint$cf = -(1/fint$rel[[1]]) Total[Rest[fint$rel] (fint$hb /. fint$f_FrobInt :> HoldForm[fint$f])];
    <|"relation" -> fint$rel, "closedForm" -> fint$cf, "confirmed" -> fint$ok,
      "residual" -> N[fint$resid, 3], "digits" -> {fint$d1, fint$d2}|>]];

(* monomials of total weight w in constants given with their weights *)
FrobIntConstants[fint$gens : {{_, _Integer?Positive} ..}, fint$w_Integer?NonNegative] := Module[{fint$ex},
  fint$ex = FrobeniusSolve[fint$gens[[All, 2]], fint$w];
  Sort[(Times @@ (fint$gens[[All, 1]]^#)) & /@ fint$ex]];
(* the usual constants of the words with the letters 0, 1, -1 *)
FrobIntConstants[fint$w_Integer?NonNegative] := Module[{fint$all},
  fint$all = FrobIntConstants[{{Pi, 1}, {Log[2], 1}, {Zeta[3], 3}, {PolyLog[4, 1/2], 4}, {Zeta[5], 5},
      {PolyLog[5, 1/2], 5}}, fint$w];
  Select[fint$all, EvenQ[Exponent[#, Pi]] &]];

(* ================= normal form of words with square roots ====================
   Class: kernels that are rational functions of t and of square roots of polynomials.
   Such a kernel is a sum over the products y_S of the roots, R_S(t) y_S, and every part is
   reduced (Hermite) to
       basis letters:  1/(t - a)                       (rational part)
                       t^m / Y_S,  m = 0 .. deg - 2     (first and second kind)
                       1/((t - a) Y_S),  Y_S(a) != 0    (third kind)
       plus the derivative of a function f of the same class.
   The basis letters are linearly independent modulo derivatives, so the words in them are
   linearly independent over the field of the class (Deneufchatel, Duchamp, Hoang Ngoc Minh,
   Solomon 2011), and the normal form is unique.  A derivative inside a word is removed by
   partial integration, which lowers the weight. *)
FrobIntReduce::class = "The word `1` has letters outside the class of rational functions and square roots of polynomials; it is left as it is.";
FrobIntReduce::dep = "The radicands `1` are dependent: their product is a square. The normal form is not defined for them.";
FrobIntReduce::base = "A primitive is singular at the base point `1`; the word `2` is left as it is.";

If[!AssociationQ[$fintRG], $fintRG = <||>; $fintRGinv = <||>];
(* the root of p as an expression: Sqrt[c] g, where c > 0 is the numerical content of p and the
   symbol g stands for the root of the primitive polynomial p/c *)
fintRGen[fint$p_, fint$t_] := Module[{fint$q = Expand[fint$p], fint$c},
  If[!PolynomialQ[fint$q, fint$t] || FreeQ[fint$q, fint$t], Throw[$Failed, fintRtag]];
  fint$c = Abs[First[FactorTermsList[fint$q]]]; fint$q = Expand[fint$q/fint$c];
  If[!KeyExistsQ[$fintRG, fint$q], With[{fint$g = Unique["fr"]}, $fintRG[fint$q] = fint$g; $fintRGinv[fint$g] = fint$q]];
  Sqrt[fint$c] $fintRG[fint$q]];
fintRUser[fint$g_] := Factor[$fintRGinv[fint$g]];
fintRGens[fint$e_] := Select[Keys[$fintRGinv], !FreeQ[fint$e, #] &];
fintLetterHeadQ[fint$a_] := MatchQ[fint$a, _sqrt | _comb | _nsqrt | _ncomb | _ker | _dlog | _form];

fintRExpr[fint$f_, fint$t_] := Module[{fint$e, fint$gs},
  fint$e = fint$f /. Power[fint$p_, fint$r_] /; (!FreeQ[fint$p, fint$t] && !IntegerQ[fint$r] && IntegerQ[2 fint$r]) :> fintRGen[fint$p, fint$t]^(2 fint$r);
  fint$gs = Join[{fint$t}, fintRGens[fint$e]];
  fint$e = Together[fint$e];
  If[!(PolynomialQ[Numerator[fint$e], fint$gs] && PolynomialQ[Denominator[fint$e], fint$gs]), Throw[$Failed, fintRtag]];
  fint$e];
fintRD[F_, fint$t_] := D[F, fint$t] + Sum[D[F, fint$g] D[$fintRGinv[fint$g], fint$t]/(2 fint$g), {fint$g, fintRGens[F]}];
fintRKer[fint$a_, fint$t_] /; (FreeQ[fint$a, fint$t] && !fintLetterHeadQ[fint$a]) := 1/(fint$t - fint$a);
fintRKer[sqrt[fint$p_], fint$t_] := 1/fintRGen[fint$p, fint$t];
fintRKer[comb[fint$a_, fint$p_], fint$t_] /; FreeQ[fint$a, fint$t] := 1/((fint$t - fint$a) fintRGen[fint$p, fint$t]);
fintRKer[nsqrt[fint$q_, fint$p_], fint$t_] := fintRExpr[fint$q, fint$t]/fintRGen[fint$p, fint$t];
fintRKer[ncomb[fint$a_, fint$q_, fint$p_], fint$t_] /; FreeQ[fint$a, fint$t] := fintRExpr[fint$q, fint$t]/((fint$t - fint$a) fintRGen[fint$p, fint$t]);
fintRKer[ker[fint$f_], fint$t_] := fintRExpr[fint$f, fint$t];
fintRKer[dlog[fint$f_], fint$t_] := With[{F = fintRExpr[fint$f, fint$t]}, Together[fintRD[F, fint$t]/F]];
fintRKer[_, _] := Throw[$Failed, fintRtag];

(* a kernel as a sum over the products of roots: <| {g1, g2, ...} -> R(t), ... |> *)
fintRDecomp[F_, fint$t_] := Module[{fint$gs = fintRGens[F], fint$terms},
  If[PossibleZeroQ[F], Return[<||>]];
  fint$terms = Catch[fintNormalOne[F, fint$t, {#, #^2 - $fintRGinv[#]} & /@ fint$gs, {}], finttag];
  If[!ListQ[fint$terms], Throw[$Failed, fintRtag]];
  DeleteCases[Merge[(Sort[#[[3, All, 1]]] -> #[[1]]/#[[2]]) & /@ fint$terms, Together[Total[#]] &], 0]];

(* the product of the roots of S: y_S = h Y with Y^2 = P squarefree *)
fintREig[S_List, fint$t_] := fintREig[S, fint$t] = Module[{fint$pi = Times @@ ($fintRGinv /@ S), fint$h = 1, fint$pt},
  Do[If[!FreeQ[fint$f[[1]], fint$t], fint$h = fint$h fint$f[[1]]^Quotient[fint$f[[2]], 2]], {fint$f, FactorSquareFreeList[fint$pi]}];
  fint$pt = Cancel[fint$pi/fint$h^2];
  If[FreeQ[fint$pt, fint$t], Message[FrobIntReduce::dep, fintRUser /@ S]; Throw[$Failed, fintRtag]];
  <|"h" -> fint$h, "P" -> Expand[fint$pt], "d" -> Exponent[fint$pt, fint$t]|>];

(* reduction of R(t) y_S: {list of {coefficient, basis letter}, f} with  R y_S = Sum + f' *)
fintRHermite[S_List, R_, fint$t_] := Module[
  {P = 1, fint$d = 0, fint$h = 1, Q, fint$nn, fint$dd, fint$fl, fint$cst, fint$br, fint$nb, fint$ee, fint$radnb, fint$amax, A, fint$cc, fint$bs, fint$eq, fint$un, fint$sol,
   fint$basis = {}, fint$f, fint$roots},
  If[S =!= {}, With[{fint$eg = fintREig[S, fint$t]}, P = fint$eg["P"]; fint$d = fint$eg["d"]; fint$h = fint$eg["h"]]];
  Q = Together[If[S === {}, R, R fint$h P]];
  fint$nn = Numerator[Q]; fint$dd = Denominator[Q];
  fint$fl = Select[FactorList[fint$dd], !FreeQ[#[[1]], fint$t] &];
  fint$cst = Cancel[fint$dd/Times @@ (#[[1]]^#[[2]] & /@ fint$fl)];
  fint$nn = fint$nn/fint$cst; fint$dd = Expand[fint$dd/fint$cst];
  fint$br = If[fint$d > 0, Select[fint$fl, Together[PolynomialRemainder[P, #[[1]], fint$t]] === 0 &], {}];
  fint$nb = Complement[fint$fl, fint$br];
  fint$ee = Times @@ (#[[1]]^(#[[2]] - 1) & /@ fint$nb) Times @@ (#[[1]]^#[[2]] & /@ fint$br);
  fint$radnb = Times @@ fint$nb[[All, 1]];
  fint$amax = Exponent[fint$ee, fint$t] + Max[Exponent[fint$nn, fint$t] - Exponent[fint$dd, fint$t] - fint$d + 1, 0] + 1;
  A = Sum[fintca[fint$i] fint$t^fint$i, {fint$i, 0, fint$amax}];
  fint$cc = If[fint$d >= 2, Sum[fintcq[fint$i] fint$t^fint$i, {fint$i, 0, fint$d - 2}], 0];
  fint$bs = Table[Sum[fintcb[fint$k, fint$i] fint$t^fint$i, {fint$i, 0, Exponent[fint$nb[[fint$k, 1]], fint$t] - 1}], {fint$k, Length[fint$nb]}];
  fint$eq = fint$nn - ((D[A, fint$t] P + A D[P, fint$t]/2) fint$radnb
       - A P Sum[(fint$nb[[fint$k, 2]] - 1) D[fint$nb[[fint$k, 1]], fint$t] Cancel[fint$radnb/fint$nb[[fint$k, 1]]], {fint$k, Length[fint$nb]}]
       - A fint$radnb Sum[fint$br[[fint$k, 2]] Cancel[P/fint$br[[fint$k, 1]]] D[fint$br[[fint$k, 1]], fint$t], {fint$k, Length[fint$br]}]
       + fint$cc fint$dd + Sum[fint$bs[[fint$k]] Cancel[fint$dd/fint$nb[[fint$k, 1]]], {fint$k, Length[fint$nb]}]);
  fint$un = Join[Table[fintca[fint$i], {fint$i, 0, fint$amax}], If[fint$d >= 2, Table[fintcq[fint$i], {fint$i, 0, fint$d - 2}], {}],
     Flatten[Table[fintcb[fint$k, fint$i], {fint$k, Length[fint$nb]}, {fint$i, 0, Exponent[fint$nb[[fint$k, 1]], fint$t] - 1}]]];
  fint$sol = Quiet[Solve[Thread[CoefficientList[Numerator[Together[fint$eq]], fint$t] == 0], fint$un], Solve::svars];
  If[fint$sol === {}, Throw[$Failed, fintRtag]];
  fint$sol = Join[First[fint$sol], Thread[fint$un -> 0]];
  A = Together[A //. fint$sol]; fint$cc = fint$cc //. fint$sol; fint$bs = fint$bs //. fint$sol;
  (* first and second kind *)
  If[fint$d >= 2, Do[With[{fint$c = Together[Coefficient[fint$cc, fint$t, fint$m]]},
       If[fint$c =!= 0, AppendTo[fint$basis, {fint$c, fintTok["k", S, fint$m]}]]], {fint$m, 0, fint$d - 2}]];
  (* third kind (S = {}: the letters of the GPLs) *)
  Do[With[{fint$phi = fint$nb[[fint$k, 1]], B = fint$bs[[fint$k]]},
      fint$roots = If[Exponent[fint$phi, fint$t] == 1, {Together[-Coefficient[fint$phi, fint$t, 0]/Coefficient[fint$phi, fint$t, 1]]},
         fint$t /. Solve[fint$phi == 0, fint$t]];
      Do[With[{fint$c = Together[(B/D[fint$phi, fint$t]) /. fint$t -> fint$a]},
          If[fint$c =!= 0, AppendTo[fint$basis, {fint$c, If[S === {}, fintTok["rat", {}, fint$a], fintTok["third", S, fint$a]]}]]],
        {fint$a, fint$roots}]],
    {fint$k, Length[fint$nb]}];
  fint$f = If[PossibleZeroQ[A], 0, If[S === {}, A/fint$ee, A (Times @@ S)/(fint$h fint$ee)]];
  {fint$basis, fint$f}];

fintTokKer[fintTok["rat", {}, fint$a_], fint$t_] := 1/(fint$t - fint$a);
fintTokKer[fintTok["k", S_, fint$m_], fint$t_] := fint$t^fint$m fintREig[S, fint$t]["h"]/(Times @@ S);
fintTokKer[fintTok["third", S_, fint$a_], fint$t_] := fintREig[S, fint$t]["h"]/((fint$t - fint$a) Times @@ S);
fintTokLetter[fintTok["rat", {}, fint$a_], fint$t_] := fint$a;
fintTokLetter[fintTok["k", S_, fint$m_], fint$t_] := With[{fint$h = fintREig[S, fint$t]["h"]},
  If[Length[S] == 1 && fint$h === 1, If[fint$m == 0, sqrt[fintRUser[S[[1]]]], nsqrt[fint$t^fint$m, fintRUser[S[[1]]]]],
    ker[fint$t^fint$m fint$h/(Times @@ (Sqrt[fintRUser[#]] & /@ S))]]];
fintTokLetter[fintTok["third", S_, fint$a_], fint$t_] := With[{fint$h = fintREig[S, fint$t]["h"]},
  If[Length[S] == 1 && fint$h === 1, comb[fint$a, fintRUser[S[[1]]]],
    ker[fint$h/((fint$t - fint$a) Times @@ (Sqrt[fintRUser[#]] & /@ S))]]];

(* a kernel -> {basis part as list of {coefficient, letter}, primitive f of the rest} *)
fintRKernelSplit[K_, fint$t_] := Module[{fint$dec = fintRDecomp[K, fint$t], fint$basis = {}, fint$f = 0, fint$r},
  KeyValueMap[(fint$r = fintRHermite[#1, #2, fint$t]; fint$basis = Join[fint$basis, fint$r[[1]]]; fint$f += fint$r[[2]]) &, fint$dec];
  {fint$basis, fint$f}];

(* f at the base point (principal roots) *)
fintRAtBase[fint$f_, fint$t_, fint$t0_] := Module[{fint$v},
  fint$v = Quiet[Check[(fint$f /. fint$g_Symbol /; KeyExistsQ[$fintRGinv, fint$g] :> Sqrt[$fintRGinv[fint$g]]) /. fint$t -> fint$t0, $Failed]];
  If[fint$v === $Failed || !FreeQ[fint$v, ComplexInfinity | Indeterminate | DirectedInfinity],
    Throw[{"base", fint$t0}, fintRtag]];
  fint$v];

(* a word of kernels and basis letters -> combination of basis words fintW[letter, ...] *)
fintRWord[fint$items_List, fint$t_, fint$t0_] := Module[{fint$key = {fint$items, fint$t, fint$t0}, fint$n = Length[fint$items], fint$i, fint$sp, fint$f, fint$f0, fint$fx, fint$res, fint$ko},
  If[fint$n == 0, Return[1]];
  If[KeyExistsQ[$fintRMemo, fint$key], Return[$fintRMemo[fint$key]]];
  fint$i = Max[Flatten[Position[fint$items, _?(Head[#] =!= fintTok &), {1}, Heads -> False]], 0];
  If[fint$i == 0, Return[fintW @@ fint$items]];
  fint$ko[fint$it_] := If[Head[fint$it] === fintTok, fintTokKer[fint$it, fint$t], fint$it];
  fint$sp = fintRKernelSplit[fint$items[[fint$i]], fint$t];
  fint$res = Sum[fint$b[[1]] fintRWord[ReplacePart[fint$items, fint$i -> fint$b[[2]]], fint$t, fint$t0], {fint$b, fint$sp[[1]]}];
  fint$f = Together[fint$sp[[2]]];
  If[fint$f =!= 0,
    fint$fx = (fint$f /. fint$t -> fintX) /. fint$g_Symbol /; KeyExistsQ[$fintRGinv, fint$g] :> fintG[fint$g];
    Which[
      fint$n == 1, fint$res += fint$fx - fintRAtBase[fint$f, fint$t, fint$t0],
      fint$i == fint$n, fint$f0 = fintRAtBase[fint$f, fint$t, fint$t0];
        fint$res += fintRWord[Append[fint$items[[;; fint$n - 2]], Together[fint$ko[fint$items[[fint$n - 1]]] (fint$f - fint$f0)]], fint$t, fint$t0],
      fint$i == 1,
        fint$res += fint$fx fintRWord[Rest[fint$items], fint$t, fint$t0] -
           fintRWord[Prepend[fint$items[[3 ;;]], Together[fint$f fint$ko[fint$items[[2]]]]], fint$t, fint$t0],
      True,
        fint$res += fintRWord[Join[fint$items[[;; fint$i - 2]], {Together[fint$ko[fint$items[[fint$i - 1]]] fint$f]}, fint$items[[fint$i + 1 ;;]]], fint$t, fint$t0] -
           fintRWord[Join[fint$items[[;; fint$i - 1]], {Together[fint$f fint$ko[fint$items[[fint$i + 1]]]]}, fint$items[[fint$i + 2 ;;]]], fint$t, fint$t0]]];
  $fintRMemo[fint$key] = fint$res];

fintRObj[fint$obj : FrobInt[fint$word_List, fint$spec : {fint$t_Symbol, fint$t0_, ___, fint$x_}, fint$o___]] /;
    (FreeQ[fint$word, _List, {1}] && FreeQ[{fint$o}, "Algebraic"]) := Module[{fint$items, fint$r},
  fint$r = Catch[Block[{$fintRMemo = <||>},
      fint$items = Together[fintRKer[#, fint$t]] & /@ fint$word;
      fintRWord[fint$items, fint$t, fint$t0]], fintRtag];
  Which[
    fint$r === $Failed, Message[FrobIntReduce::class, fint$obj]; fintKeep[fint$obj],
    MatchQ[fint$r, {"base", _}], Message[FrobIntReduce::base, fint$r[[2]], fint$obj]; fintKeep[fint$obj],
    True,
      fint$r = Expand[fint$r] //. fintG[fint$g_]^fint$n_Integer /; (fint$n >= 2 || fint$n <= -1) :>
           ($fintRGinv[fint$g] /. fint$t -> fintX)^Quotient[fint$n, 2] fintG[fint$g]^Mod[fint$n, 2];
      fint$r /. {fintW[fint$toks___] :> FrobInt[fintTokLetter[#, fint$t] & /@ {fint$toks}, fint$spec, fint$o],
            fintG[fint$g_] :> FrobIntRoot[fintRUser[fint$g], fint$spec, fint$o]} /. fintX -> fint$x]];
fintRObj[fint$obj_] := fint$obj;

(* products of words on the same path are sums of words (shuffle product) *)
fintShuf[{}, fint$v_List] := {fint$v};
fintShuf[fint$u_List, {}] := {fint$u};
fintShuf[fint$u_List, fint$v_List] := Join[Prepend[#, First[fint$u]] & /@ fintShuf[Rest[fint$u], fint$v],
   Prepend[#, First[fint$v]] & /@ fintShuf[fint$u, Rest[fint$v]]];
fintLinear[fint$e_] := FixedPoint[
   Expand[# /. {FrobInt[fint$u_List, fint$s_, fint$o___]^fint$n_Integer /; (fint$n >= 2 && FreeQ[fint$u, _List, {1}]) :>
        FrobInt[fint$u, fint$s, fint$o]^(fint$n - 2) Total[FrobInt[#, fint$s, fint$o] & /@ fintShuf[fint$u, fint$u]],
      FrobInt[fint$u_List, fint$s_, fint$o___] FrobInt[fint$v_List, fint$s_, fint$o___] /; (FreeQ[fint$u, _List, {1}] && FreeQ[fint$v, _List, {1}]) :>
        Total[FrobInt[#, fint$s, fint$o] & /@ fintShuf[fint$u, fint$v]]}] &, Expand[fint$e], 50];
FrobIntShuffle[fint$e_] := fintLinear[fint$e];

fintRootRed[fint$e_] := fint$e //. FrobIntRoot[fint$p_, fint$s : {fint$t_Symbol, __, fint$x_}, fint$o___]^fint$n_Integer /; (fint$n >= 2 || fint$n <= -1) :>
    (fint$p /. fint$t -> fint$x)^Quotient[fint$n, 2] FrobIntRoot[fint$p, fint$s, fint$o]^Mod[fint$n, 2];

Options[FrobIntReduce] = {"Roots" -> "Continued", "Shuffle" -> True};
FrobIntReduce[fint$expr_, OptionsPattern[]] := Module[{fint$objs, fint$res},
  fint$objs = DeleteDuplicates[Cases[{fint$expr}, FrobInt[_List, {_Symbol, __}, ___], {0, Infinity}]];
  fint$res = fint$expr /. Dispatch[(# -> fintRObj[#]) & /@ fint$objs];
  fint$res = fintRootRed[Expand[fint$res]];
  (* the shuffle product is used for the words that were reduced; a word that was left as it is
     (fintKeep) may have a divergence at the base point for which the product rule does not hold *)
  If[TrueQ[OptionValue["Shuffle"]], fint$res = fintRootRed[fintLinear[fint$res]]];
  fint$res = fint$res /. fintKeep[fint$o_] :> fint$o;
  fint$res = Collect[fint$res, _FrobInt, Simplify[fintRootRed[Expand[Together[#]]]] &];
  If[OptionValue["Roots"] === "Principal",
    fint$res /. FrobIntRoot[fint$p_, {fint$t_Symbol, __, fint$x_}, ___] :> Sqrt[fint$p /. fint$t -> fint$x], fint$res]];

(* the reduction of one kernel, for inspection:  kernel = Sum coefficient * letter + d(primitive)/dt *)
FrobIntKernelReduce[fint$letter_, fint$t_Symbol] := Module[{fint$r},
  fint$r = Catch[fintRKernelSplit[Together[fintRKer[fint$letter, fint$t]], fint$t], fintRtag];
  If[!ListQ[fint$r] || Length[fint$r] != 2 || MatchQ[fint$r, {"base", _}], Return[$Failed]];
  <|"letters" -> ({#[[1]], fintTokLetter[#[[2]], fint$t]} & /@ fint$r[[1]]),
    "primitive" -> (fint$r[[2]] /. fint$g_Symbol /; KeyExistsQ[$fintRGinv, fint$g] :> Sqrt[fintRUser[fint$g]])|>];

If[FileExistsQ[FileNameJoin[{$FrobIntDir, "FrobIntFast.wl"}]],
  Get[FileNameJoin[{$FrobIntDir, "FrobIntFast.wl"}]]];

] (* end If *)
