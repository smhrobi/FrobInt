# General evaluator reference

See the [installation and first calculation](../README.md) and [full user manual](FrobInt.pdf). This reference covers the original evaluator, including features introduced in releases 2.4 and 2.5.

## Syntax

    FrobInt[{w1, w2, ..., wn}, {t, t0, t1}]

is the iterated integral along the straight line from `t0` to `t1`,

    Int_{t0}^{t1} k_{w1}(t) dt  Int_{t0}^{t} k_{w2}(t') dt'  ...  Int_{t0}^{..} k_{wn}(..) d..

The leftmost letter is the outermost integration, as in `G(a1, ..., an; x)`.

### Letters

| letter | kernel | remark |
|---|---|---|
| `a` (a number) | `1/(t - a)` | the letter of a GPL |
| `sqrt[p]` | `1/Sqrt[p]` | `p` a polynomial in `t` |
| `comb[a, p]` | `1/((t - a) Sqrt[p])` | |
| `nsqrt[q, p]` | `q/Sqrt[p]` | `q` a polynomial or rational function |
| `ncomb[a, q, p]` | `q/((t - a) Sqrt[p])` | |
| `ker[f]` | `f(t)` | any kernel, see below |
| `dlog[f]` | `d log f` | in one or several variables |
| `form[{f1, ..., fn}]` | `f1 dx1 + ... + fn dxn` | several variables |

In `ker[f]`, `dlog[f]` and `form[...]` the function `f` may be any rational expression of

- the variables;
- powers `p^e` of polynomials with any numerical exponent: `Sqrt[p]`, `p^(1/3)`, `p^(1/5 + I/3)`;
- functions defined by a linear differential equation: `EllipticK`, `EllipticE`,
  `Hypergeometric2F1`, `HypergeometricPFQ`, Bessel functions, `Log`, `ArcTan`, ..., and
  `DifferentialRoot` objects;
- algebraic functions, declared with the option `"Algebraic"`.

### The GPLs

A word of numbers is a GPL:

    G(a1, ..., an; x)  =  FrobInt[{a1, ..., an}, {t, 0, x}]

| | syntax |
|---|---|
| FrobInt | `FrobInt[{-1/3, 1, 0, 2}, {t, 0, 9/10}]` |
| GiNaC (`ginsh`) | `evalf(G({-1/3, 1, 0, 2}, 9/10));` |
| PolyLogTools | `Ginsh[G[-1/3, 1, 0, 2, 9/10], {}]` |

Trailing zeros are regularised as usual, `G(0; x) = Log[x]`; a letter on the path is passed as in
GiNaC (option `"Bow"`).

### Paths

| path | meaning |
|---|---|
| `{t, t0, t1}` | straight line |
| `{t, t0, w1, ..., t1}` | broken line through `w1`, ... (to go around a singular point) |
| `{t, t0, Infinity}` | also `-Infinity`, `DirectedInfinity[z]` |
| `{{x, y}, P0, P1, ...}` | several variables: straight lines `P0 -> P1 -> ...` |

### Options

| option | default | meaning |
|---|---|---|
| `"Digits"` | `30` | number of correct digits, any number |
| `"Bow"` | `"Below"` | side on which a singular point on the path is passed; `"Below"` moves the path by `-i0` times its direction (the GiNaC convention), `"Above"` the other way |
| `"AllPoints"` | `False` | `True`: the values at every point of the path |
| `"Algebraic"` | `{}` | `{u -> {P, u0}}`: the symbol `u` is the root of `P(t, u) = 0` nearest to `u0` at the base point |
| `"StepRatio"` | `1/4` | step in units of the radius of convergence |
| `"GuardBits"` | `64` | extra working precision |

### All functions

| call | result |
|---|---|
| `FrobInt[word, path]` | one number |
| `FrobInt[{word1, word2, ...}, path]` | a list; shared inner parts are computed once |
| `FrobIntSystem[{M1, ...}, {letter1, ...}, g0, path, "Order" -> n]` | `dg = eps Sum_l M_l omega_l g`: the coefficients `{g_0, ..., g_n}` of `eps^k` |
| `FrobIntSolve[A, eps, g0, path, "Order" -> n]` | `dg = A g` with `A = A0 + eps A1 + ...` and any rational `A0` (elliptic and higher blocks as they are given); several variables: `A = {Ax, Ay, ...}` |
| `FrobIntN[expr, {x -> x0, ...}, "Digits" -> n]` | the number for an expression with symbolic `FrobInt` objects |
| `FrobIntReduce[expr]` | the normal form of the words with rational and square-root letters |
| `FrobIntKernelReduce[letter, t]` | a kernel as basis letters plus the derivative of a primitive |
| `FrobIntD[expr, y]` | the derivative with respect to any symbol |
| `FrobIntSeries[word, {t, t0, ..., c}, n]` | the local series around the end point of the path |
| `FrobIntRoot[p, path]` | the square root of `p` at the end of the path, continued along it |
| `FrobIntShuffle[expr]` | products of words on the same path as sums of words |
| `FrobIntConstants[w]` | constants of weight `w` for `FrobIntRecognize` |
| `FrobIntKernel[letter, t]` | the kernel of a letter as an expression |
| `FrobIntInfo[]` | error estimate, number of steps and time of the last call |
| `FrobIntRecognize[expr, {c1, c2, ...}]` | integer relation of a value with constants, checked with more digits |
| `FrobIntQuit[]` | stops the engine process |

### Symbolic results

With a symbol in a letter or in a point of the path, `FrobInt[...]` is not evaluated. It is then the
name of the function, and a result is written as an ordinary expression in such objects:

```mathematica
res = Pi^2/6 FrobInt[{0, 1/y}, {t, 0, x}] + 2 FrobInt[{sqrt[t (t + 4)], -1}, {t, 0, x}]^2

res /. {x -> 9/10, y -> 1/3}                               (* numbers for the symbols: 30 digits *)
FrobIntN[res, {x -> 9/10, y -> 1/3}, "Digits" -> 100]      (* any digits *)
D[res, x]                                                  (* derivative in the end point *)
```

- `FrobIntN[expr, rules, options]` replaces the symbols and evaluates every `FrobInt` object of the
  expression with the given options. Objects with the same path go to the engine together, so that
  common inner parts are computed once.
- `D` knows the derivative with respect to the end point,
  `d/dx I(w1, w2, ...; t0 -> x) = k_w1(x) I(w2, ...; t0 -> x)`, and to the base point,
  `d/dt0 I(..., wn; t0 -> x) = -k_wn(t0) I(..., w(n-1); t0 -> x)`, for a path in one variable.
  With these a result can be checked against its differential equation.
- An option written in an object (`"Bow"`, `"Algebraic"`) stays with it.
- `FrobInt[{}, path]` is 1.

### Properties: normal form, derivatives, local series, constants

These four functions make a result in FrobInt words an analytic result: it has a unique form, it
can be differentiated in every variable, its behaviour at singular points can be written down, and
its constants can be identified.

**1. Normal form.** For words whose letters are rational functions and square roots of polynomials
(any number of roots, any genus):

```mathematica
q = t (t + 1) (t + 4) (t + 9);
FrobIntKernelReduce[nsqrt[t^4, q], t]
   (* t^4/y = 105/y + 1607/6 t/y + 539/6 t^2/y + d/dt[(2 t - 35) y/6] *)
FrobIntReduce[FrobInt[{nsqrt[t^4, q], -1}, {t, 1, x}]]
   (* a combination of words in the letters sqrt[q], nsqrt[t, q], nsqrt[t^2, q], -1 *)
FrobIntReduce[FrobInt[{ker[1/((t + 1) (t + 2))], sqrt[q]}, {t, 1, x}]
   - FrobInt[{-1, sqrt[q]}, {t, 1, x}] + FrobInt[{-2, sqrt[q]}, {t, 1, x}]]          (* 0 *)
```

- Every kernel is reduced to basis letters plus a total derivative. The basis letters are `a`
  (rational part), `sqrt[p]` and `nsqrt[t^m, p]` with `m <= deg p - 2` (first and second kind) and
  `comb[a, p]` with `p(a) != 0` (third kind). A product of several roots is written as
  `ker[t^m/(Sqrt[p1] Sqrt[p2])]`.
- A total derivative inside a word is removed by partial integration; this lowers the weight.
  Products of words on the same path become sums of words (shuffle product).
- For the hypotheses behind independence of words, see [Deneufchâtel et al.](https://arxiv.org/abs/1101.4497).
  For square-root alphabets see [Ablinger et al.](https://arxiv.org/abs/1407.1822).
  An unevaluated expression outside the supported reduction class does not establish independence.
- The coefficients contain `FrobIntRoot[p, path]`: the square root of `p` at the end of the path with
  the sign that FrobInt uses there (principal at the base point, continued along the path). It is
  `Sqrt[p]` at the end point as long as `p` does not cross the negative real axis on the path;
  `FrobIntReduce[expr, "Roots" -> "Principal"]` writes it that way.
- Words with other letters (other powers, special functions, several variables) are left as they are.

**2. Derivative with respect to any symbol.**

```mathematica
FrobIntD[expr, y]                 (* end point, base point and letters may depend on y *)
FrobIntReduce[FrobIntD[FrobInt[{0, 1/y}, {t, 0, x}], y]]            (* FrobInt[{1/y}, {t, 0, x}]/y *)
e1 = FrobInt[{sqrt[t (t - 1) (t - lam)]}, {t, 0, x}];
FrobIntReduce[lam (lam - 1) FrobIntD[FrobIntD[e1, lam], lam] + (2 lam - 1) FrobIntD[e1, lam] + e1/4]
   (* the Picard-Fuchs equation: only an algebraic function of x is left *)
```

The derivative of a word is a combination of words; `FrobIntReduce` brings it to normal form. With
this a result can be checked against its differential equations in all variables.

**3. Local series.**

```mathematica
FrobIntSeries[{0, 1}, {t, 0, 1}, 2]     (* -Li2(t) around t = 1:  -Pi^2/6 + u + u^2/4 - u Log[u] - u^2 Log[u]/2, u = 1 - t *)
FrobIntSeries[{sqrt[(1 - t^2) (1 - t^2/3)]}, {t, 0, 1}, 2]     (* 1.7339 - 1.7321 Sqrt[1 - t] + 0.1443 (1 - t)^(3/2) *)
FrobIntSeries[{1, 0}, {t, 0}, 2]        (* around the base point:  t + t^2/4 - t Log[t] - t^2 Log[t]/2 *)
```

`FrobIntSeries[word, {t, t0, ..., c}, n]` is the expansion around the end point `c` of the path up to
the power `n` of the local variable `u`: `u = t - c` at a regular point; `u = (t - c)/w` at a singular
point, where `w` is the direction from `c` back along the path, so that `u > 0` on the path (`c - t`
for a real path from the left); `u = w/t` at infinity. The coefficients are numbers with the digits
asked for. Powers of `Log[u]` and non-integer powers of `u` appear as the letters require.

**4. Constants.**

```mathematica
FrobIntRecognize[FrobInt[{0, 0, 1, -1}, {t, 0, 1}], FrobIntConstants[4], "Digits" -> 80]
   (* closedForm -> (19 Pi^4 - 2520 Log[2] Zeta[3])/1440, confirmed -> True *)
p = (1 - t^2) (1 - t^2/3);
FrobIntRecognize[FrobInt[{nsqrt[t^2, p]}, {t, 0, 1}], {EllipticK[1/3], EllipticE[1/3]}]
   (* closedForm -> 3 EllipticK[1/3] - 3 EllipticE[1/3] *)
```

- The value at a singular end point is the constant term of the local series (the regularised value).
- `FrobIntRecognize[expr, {c1, c2, ...}]` searches an integer relation with the given constants at
  `"Digits"` digits and then tests it with `"CheckDigits"` (default 40) more digits, for which
  everything is evaluated again. A relation that fails this test is an accident of the search and is
  not returned.
- `FrobIntConstants[w]` gives the usual constants of weight `w` for the letters 0, 1, -1;
  `FrobIntConstants[{{c1, w1}, {c2, w2}, ...}, w]` gives all products of weight `w` of constants with
  given weights, for example of periods.

`examples/properties.m` runs these examples.

### Examples

```mathematica
Get[FileNameJoin[{Directory[], "mathematica", "FrobInt.wl"}]];

(* GPLs *)
FrobInt[{0, 1}, {t, 0, 1/2}]                                           (* -Li2(1/2), 30 digits *)
FrobInt[{-1/3, 1, 0, -1/5, 2, -1, 0, -1/2}, {t, 0, 9/10}, "Digits" -> 100]    (* weight 8 *)

(* square roots *)
p1 = (t + 2) (t + 5); p2 = (t + 3) (t + 7);
FrobInt[{sqrt[p1], -1, 0, sqrt[p2]}, {t, 1/2, 2}]
FrobInt[{sqrt[p1], -1, 0, sqrt[p2]}, {t, 1/2, 2}, "Digits" -> 1000]
FrobInt[{sqrt[(1 - t^2) (1 - t^2/3)]}, {t, 0, 1}]                      (* ends at a branch point: K(1/3) *)
FrobInt[{0, sqrt[t (t + 4)]}, {t, 0, 1/2}]                             (* base at a singular point *)
FrobInt[{sqrt[(t + 1) (t + 2) (t + 3)]}, {t, 0, Infinity}]
FrobInt[{comb[2, (t + 1) (t + 5)]}, {t, 1/2, 3}, "Bow" -> "Above"]     (* pole on the path *)

(* any powers *)
FrobInt[{ker[t^(-2/3) (1 - t)^(1/5)]}, {t, 0, 1}]                      (* Beta[1/3, 6/5] *)
FrobInt[{ker[1/(1 + (1 + t)^(1/3) + t Sqrt[2 + t])], -1}, {t, 1/3, 2}]
FrobInt[{ker[(1 + t^2)^(1/5 + I/3)/(t + 3)]}, {t, 1/3, 2}]

(* special functions and periods *)
FrobInt[{sqrt[t (t + 4)], ker[EllipticK[t]], -1}, {t, 0, 1/2}]
FrobInt[{ker[1/(t (1 - t) EllipticK[t]^2)], ker[Hypergeometric2F1[1/3, 1/2, 5/4, t]]}, {t, 1/4, 2/3}]
FrobInt[{ker[BesselJ[0, t] BesselJ[1, t]]}, {t, 0, 10}]
FrobInt[{ker[1/(1 + EllipticK[t])], dlog[1 + EllipticK[t]]}, {t, 1/4, 2/3}]

(* algebraic functions: the root of a cubic nearest to -0.7 at the base point *)
FrobInt[{ker[1/(t + 2 + u)], 0}, {t, 1/2, 2}, "Algebraic" -> {u -> {u^3 + t u + 1, -0.7}}]

(* several variables: one-forms along straight lines P0 -> P1 -> ... *)
FrobInt[{dlog[x y], dlog[1 - x y]}, {{x, y}, {0, 0}, {2/3, 3/4}}]      (* -Li2(1/2) *)
FrobInt[{dlog[r1], form[{fx, fy}]}, {{x, y}, P0, P1, P2}]

(* systems *)
FrobIntSystem[{M1, M2}, {letter1, letter2}, g0, {t, t0, t1}, "Order" -> 4]
FrobIntSolve[A0 + eps A1, eps, g0, {t, t0, t1}, "Order" -> 6]
FrobIntSolve[{Ax, Ay}, eps, g0, {{x, y}, P0, P1}, "Order" -> 6]
```

`examples/syntax.m` runs every form of the syntax and prints the result next to a known value.

## Historical weight-eight benchmarks against GiNaC

The same seven words with both programs: CPU time on one core (`bench/bench_weight8.py`; for
GiNaC the timer of `ginsh`). The values agree wherever GiNaC finished; three evaluations by GiNaC at
1000 digits were stopped before they finished.

    w1 = G(-2, 3, -1, 2, -3, 4, -5, 1; 1/2)
    w2 = G(0, 1, -1, 0, 1, 1, 0, -1; 9/10)
    w3 = G(-1/3, 1, 0, 2, -1, 0, 3, -2; 9/10)
    w4 = G(-1/3, 1, 0, -1/5, 2, -1, 0, 3; 9/10)
    w5 = G(-1/3, 1, 0, -1/5, 2, -1, 0, -1/2; 9/10)
    w6 = G(1/3, 1, 0, 1/5, 2, -1, 0, 1/2; 9/10)
    w7 = G(1/4 + I/3, 1, 0, -1/5 + I/2, 2, -1, 0, 1/4 - I/3; 9/10)

"Inside" means inside the circle `|t| <= |x|`. Example: `w5` is
`FrobInt[{-1/3, 1, 0, -1/5, 2, -1, 0, -1/2}, {t, 0, 9/10}]` and
`evalf(G({-1/3, 1, 0, -1/5, 2, -1, 0, -1/2}, 9/10))`; both give `0.000831733340255363192348712502766827...`

| word | | 16 | 30 | 100 | 300 | 1000 |
|---|---|---|---|---|---|---|
| w1: all letters outside | FrobInt | 0.6 ms | 1.0 ms | 2.5 ms | 9.2 ms | 69 ms |
| | GiNaC | 0.2 ms | 0.6 ms | 2.7 ms | 21 ms | 625 ms |
| w2: letters 0, 1, -1 | FrobInt | 1.8 ms | 3.6 ms | 10 ms | 44 ms | 411 ms |
| | GiNaC | 0.9 ms | 2.5 ms | 14 ms | 108 ms | 3.0 s |
| w3: one letter inside | FrobInt | 2.6 ms | 5.5 ms | 16 ms | 67 ms | 616 ms |
| | GiNaC | 9.1 ms | 23 ms | 123 ms | 1.0 s | 29 s |
| w4: two letters inside | FrobInt | 3.0 ms | 6.4 ms | 18 ms | 80 ms | 770 ms |
| | GiNaC | 251 ms | 548 ms | 2.8 s | 24 s | 9.4 min |
| w5: three letters inside | FrobInt | 2.9 ms | 6.3 ms | 18 ms | 80 ms | 778 ms |
| | GiNaC | 8.7 min | 8.9 min | 8.9 min | 10 min | not finished |
| w6: three letters on the path | FrobInt | 8.9 ms | 21 ms | 62 ms | 287 ms | 2.8 s |
| | GiNaC | 8.8 min | 8.7 min | 8.9 min | 10 min | not finished |
| w7: three complex letters inside | FrobInt | 3.4 ms | 8.3 ms | 26 ms | 122 ms | 1.4 s |
| | GiNaC | 17 min | 17 min | 18 min | 20 min | not finished |

The time of FrobInt grows linearly with the weight and is set by the singular points close to the
path. GiNaC is faster by up to a factor of two at 16 and 30 digits when every letter lies outside
the circle; its time grows steeply with the number of letters inside (at 30 digits: 23 ms, 0.55 s
and 9 minutes for one, two and three letters).

From Mathematica a call costs the engine time and about 5 ms: `w5` takes 11 ms at 30 digits,
23 ms at 100 digits and 0.75 s at 1000 digits.

Rational letters (in particular the letters of the GPLs) are applied by a division by their linear
factors instead of a series product. A letter with a root or a special function costs a series
product: a word of weight 4 with two square roots takes 3.7 ms at 30 digits and 1.0 s at 1000
digits (`bench/bench_words.out`, `bench/bench_general.out`).

## Layout

| path | content |
|---|---|
| `mathematica/FrobInt.wl` | Mathematica interface: letters, normal form, several variables, calls of the engine |
| `engine_py/frobint.py` | the engine (Python + python-flint): charts, generalised power series, transport, text server |
| `engine_py/frobint_ref_sqrtcharts.py` | the first engine (square roots only, charts `t = c + s^2`), kept as an independent reference |
| `examples/syntax.m` | every form of the syntax |
| `tests/test_ginac.py` | words with rational letters against GiNaC |
| `tests/test_roots.py` | square roots: closed forms, elliptic integrals, identities, FrobGGPL 0.2 values |
| `tests/test_inf.py` | end points at infinity, large arguments |
| `tests/test_pow.py` | general exponents: Beta and hypergeometric integrals, cube roots, complex powers |
| `tests/test_hol.py` | holonomic kernels: `K(t)`, `2F1`, a Calabi-Yau operator, Bessel |
| `tests/test_mma.m`, `test_mma2.m`, ..., `test_mma9.m` | the Mathematica interface: basic letters; powers, special functions, several variables; algebraic functions; `FrobIntSolve`; quotients of sums; symbolic results; normal form, derivatives and symbol names; local series and constants; the cases found by the seal tests |
| `examples/properties.m` | normal form, derivatives, local series, constants |
| `tools/protect_names.py` | gives every internal symbol of the interface a protected name (run it after editing `FrobInt.wl`) |
| `tests/test_two_engines.py` | the present engine against the first one |
| `tests/test_exact_tail.py` | nilpotent systems with states whose Taylor series is exact (a polynomial of low degree) next to large states, at high precision (2.3: the truncation tail counts the last three of the N coefficients) |
| `tests/test_mat.py` | matrix atoms (2.4): `K`, `E`, `2F1` as matrix atoms against closed forms and against scalar atoms (regular path, end at a singular point, crossing it below and above, infinity); the examples of `FrobIntSolve` with `Phi` and `Psi = Phi^-1`; a pole of order 2 (shearing); two variables with a corner; a singular base point; numbers that are not binary fractions; irrational exponents; the cache; the operator of `5F4` at its point of maximal unipotent monodromy (pole of order 5, `log^4`); a failing control in every group |
| `tests/test_mma10.m`, `tests/mat_ref_mma4.txt` | the values of `FrobIntSolve` for the 2 x 2 and 3 x 3 examples of `test_mma4.m` at 60 digits, which `test_mat.py` compares with matrix atoms; `test_mma10.m` checks the stored values against `FrobIntSolve` (`math -script test_mma10.m write` writes them) |
| `tests/test_local.py` | atoms normalised at a singular base point (2.5): the normal form `H t^R0 C` of a nilpotent residue against closed forms (also adjoint, a leg in the negative direction, a corner), a resonant residue, a Jordan block of size 5 (`5F4` at its point of maximal unipotent monodromy), holonomic atoms by Frobenius coefficients, a nilpotent system based at the singular point; refusals as failing controls |
| `tests/run_all.sh` | all tests |
| `tests/seal_engine.py`, `tests/seal_mma.m`, `tests/seal.sh` | the seal tests: random words of weight 1 to 8 over all kinds of kernels and special points, checked by identities and by an independent numerical solution (2.4: also words with the entries of a matrix atom, against the same words with scalar atoms; 2.5: an atom normalised at a singular base point against the same atom given on the first leg) |
| `bench/` | timings; `bench_weight8.py` and `bench_upto6.py` compare GPLs with GiNaC (`ginac_direct.cpp` calls libginac from C++) |

## Use from Python

```python
from frobint import G, rat, root, comb, ker, evaluate, trie_rows, system_rows
# a GPL: G(-1/3, 1, 0, 2; 9/10)
v, info = G([rat("-1/3"), rat(1), rat(0), rat(2)], [0, "9/10"], digits=100)
# two square roots; radicands are lists of coefficients, lowest power first
v, info = G([root(0), rat(-1), rat(0), root(1)], ["1/2", 2],
            radicands=[[10, 7, 1], [21, 10, 1]], digits=100)
# t^(-2/3) (1-t)^(1/5): powers of the polynomials number 0 and 1
v, info = G([ker([1], [1], pows=[(0, "-2/3"), (1, "1/5")])], [0, 1], radicands=[[0, 1], [1, -1]])
# K(t) as a kernel: equation t(1-t) K'' + (1-2t) K' - K/4 = 0 and (K, K') at the base point
v, info = G([ker([1], [1], hols=[(0, 0, 1)])], ["1/4", "1/2"],
            hol=[([["-1/4"], [1, -2], [0, 1, -1]], "1/4", [K0, K1])])
```

Numbers are given as integers, as strings (`"-1/3"`, `"0.25"`, complex `"1/3,1/7"`) or as pairs
`("1/3", "1/7")`; they are read at the working precision of the evaluation.

### Matrix atoms (2.4)

```python
from frobint import evaluate, ker, MatAtom
# dY/dt = M Y,  M = A(t)/d(t):  A = r x r matrix of polynomials (coefficient lists, lowest power first,
# [] for 0), d = their common denominator; Y given at the base point (r x c, here the 2 x 2 fundamental
# matrix of the equation of K(t) at t = 1/4: columns (K(t), K'(t)) and (K(1-t), -K'(1-t)))
A = [[[], [0, 1, -1]], [["1/4"], [-1, 2]]]          # (K, K')' = A/(t (1-t)) (K, K')
d = [0, 1, -1]
Phi = MatAtom(A, d, "1/4", [[K0, Kc0], [K1, -Kc1]])
Psi = MatAtom(A, d, "1/4", Phi0_inverse, adjoint=True)     # dZ/dt = -Z M: Z = Y^-1 along the path
# a kernel term may hold entries of matrix atoms: (atom, i, j, power)
k1 = ker([1], [1], mats=[(0, 0, 0, 1)])                     # K(t)
k2 = ker([1], [0, 1, -1], mats=[(0, 0, 0, -2)])             # 1/(t (1-t) K(t)^2)
k3 = ker([1], [1, 1], mats=[(1, 0, 1, 1), (0, 1, 0, 1)])     # Psi[0][1] Phi[1][0] / (t + 1)
res = evaluate([], [k1, k2, k3], rows, ["1/4", 2], digits=50, mat=[Phi, Psi], bow="below")
res.values        # the states at the end of the path
res.matW          # the matrix atoms at the end of the path (None if it ends at a singular point)
```

- A term is `(coef, numerator, denominator, pows, hols, mats)`; `ker(..., mats=[...])` writes it.
  Entries of the adjoint atom are written as `Z[i][j]`, `i` its row.
- `mat=[...]` takes `MatAtom` objects or tuples `(A, d, point, values[, adjoint])`; the numbers are
  read at the working precision when the evaluation starts (a `MatAtom` made earlier is fine).
- The values are given at the base point of the path; at a singular base point at a point of the
  first leg, as for holonomic atoms.
- Several variables: pull `M dx + ...` back to each straight piece, evaluate the pieces one after the
  other and pass `res.matW[a]` as the values of atom `a`, `res.values` as `init` and `res.logs` as
  `init_logs` of the next piece (`tests/test_mat.py`, part 4).
- A system `dg = (A0 + eps A1 + ...) g` with rational `A0`: `g = Phi h` with `Phi` and `Psi = Phi^-1`
  as matrix atoms and the nilpotent system `h_n' = sum_q Psi A_q Phi h_(n-q)` (`tests/test_mat.py`,
  part 2: the examples of `FrobIntSolve`).

### Atoms normalised at a singular base point (2.5)

```python
# the system of (K, theta K): t Z' = ((0, 1), (t/(4(1-t)), t/(1-t))) Z, nilpotent residue at t = 0
A = [[[], [1, -1]], [[0, "1/4"], [0, 1]]];  d = [0, 1, -1]
Phi = MatAtom(A, d, 0, [[1, 0], [0, 1]], local=True)          # Y = H(t) t^R0 C with C = 1
Psi = MatAtom(A, d, 0, [[1, 0], [0, 1]], adjoint=True, local=True)    # Z = C (H t^R0)^-1
res = evaluate([], letters, rows, [0, "1/4"], digits=50, mat=[Phi, Psi], init=constants)
# a holonomic atom by its Frobenius coefficients {(exponent, power of the logarithm): coefficient}
ode = [["-1/4"], [1, -2], [0, 1, -1]]                          # the equation of K(t)
res = evaluate([], letters, rows, [0, "1/4"], hol=[(ode, 0, {(0, 0): 1, (0, 1): "-1/2"}, True)])
```

- `S = t - point` in the path variable of the evaluation; `log S` has the argument of the direction
  of the first leg (real on a leg in the positive direction, `log|S| + i Pi` on a leg in the negative
  direction). For a straight piece `t = 0 -> 1` from the point and a physical variable `u = c t`:
  `H(t) t^R0 C = H(u/c) u^R0 c^-R0 C`.
- Matrix atom: `values = C` (`r x c`; for the adjoint atom `c x r`, `Z = C (H S^R0)^-1`). The
  canonical definition through the projections needs only a simple pole; it equals the normal form
  `H S^R0 C` when no two eigenvalues of `R0` differ by a non-zero integer. Example of a resonance: the
  companion matrix of the equation of `K` at `t = 0` (eigenvalues 0 and -1).
- Holonomic atom: `values = {(x, j): c}` or a list of `((x, j), c)`; `y_(x,j)` has the leading term
  `S^x log^j(S)/j!` and vanishing coefficients at every other basis position `(x', k)`; exponents that
  are not rational are matched to 1e-8. At a regular point the labels are `(k, 0)`, `k < r`, with
  `psi^(k)(point) = k! c`.
- The atom must be given at the base point; at a point where it is regular, `C` (or the labels
  `(k, 0)`) are its values there. The states of the system are the regularised constants at the base
  as before (`init`).
## Conventions

- Leftmost letter = outermost integration.
- `p^e = Exp[e Log[p]]` with the principal logarithm at the base point (just after it, if `p`
  vanishes there), continued along the path. Special functions have their Mathematica values at
  the base point and are continued along the path.
- A base point at a singular point is regularised: `G(0; 0 -> x) = Log[x]`; in general the
  regularised value is the coefficient of `S^0 Log[S]^0` of the local expansion.
- A path may end at a singular point or at infinity; the regularised value is returned.
  A base point at infinity is not supported yet.
- The shuffle product holds for regularised values when the divergences at the point are
  logarithmic (simple poles, as for GPLs). With a divergence like a power (a kernel that grows
  like `t^(-1/2)` at infinity, a pole of a root letter at its own branch point) the finite part of
  a product is not the product of the finite parts.
- A singular point on the path is crossed on the side given by `"Bow"`. `"Below"` moves the path by
  `-i0` times its direction. This is the GiNaC convention for letters on the path.
- Difference from FrobGGPL 0.2: at a base point that is a branch point, 0.2 fixes the sign of the
  root by the principal roots of the chart, which can give the opposite sign when leaving to the
  left (example: `sqrt[1 - t^2]` from `1` to `1/2`: 0.2 returns `+Pi/3`, FrobInt `-Pi/3`). Version
  0.2 also stops where a radicand is negative on the path.

## Limits

- The normal form (`FrobIntReduce`) is implemented for rational functions and square roots of
  polynomials in one variable. For other powers, for special functions as kernels and for one-forms
  in several variables the words are left as they are; the uniqueness statement does not cover them.
- `FrobIntReduce` needs that the primitives it removes are finite at the base point. A word whose base
  point is a pole of higher order of a letter is left as it is.
- In `D` and `FrobIntD` the value of the first letter at the end point is written with `FrobIntRoot`
  for square roots. For other powers and for special functions it is written with Mathematica's
  principal values.
- The interface lives in the `Global` context (its letters are shared with FrobGGPL 0.2). All its
  internal symbols have protected names (`fint$...`), so that a user's symbol of any name can be used
  as variable or parameter.

- The functions must enter the kernels rationally (`Sqrt[EllipticK[t]]` or `Gamma[t]` are outside).
  A zero of a denominator is a singular point that the engine does not know in advance: it finds it
  through the convergence test and shortens its steps, but a path cannot pass through such a zero,
  and it cannot start or end where a denominator has a logarithm at leading order.
- The base of a non-integer power must be a polynomial (write `Sqrt[1-t]/Sqrt[1+t]`).
- `FrobIntSolve`: `A` polynomial in `eps`, `A0` rational, regular base point and corners.
- Paths with corners in several variables: special functions take principal values at the corners;
  powers and algebraic functions are continued.
- No chart at an irregular singular point of a kernel (Bessel at infinity).
- Atoms normalised at a singular base point (2.5): a matrix atom needs a simple pole there (no
  shearing: the canonical coordinates would depend on it); a holonomic atom any regular singular point.
  Available from Python only.
- Matrix atoms: `M` rational in the path variable; available from Python (`evaluate(..., mat=...)`),
  not through the text server or the Mathematica interface. At a singular point a pole of higher order
  must be reduced to a simple pole by a diagonal shearing (Feynman-integral systems and companion
  matrices are), otherwise the chart stops with a message; a path may still pass such a point along a
  broken line around it. Multiple exponents of the residue must be rational (as for holonomic atoms).
  Columns of a matrix atom whose local share is below the working accuracy are set to zero at a
  singular point (as for holonomic atoms).
- The truncation error is an estimate. The rounding error is carried by ball arithmetic, except
  inside the recurrences of holonomic kernels, which run on midpoints with an attached allowance.

## Tests

```bash
bash tests/seal.sh                     # the seal tests (random words; several minutes)
bash tests/run_all.sh                  # everything below
python3 tests/test_ginac.py 40 120     # digits, number of words
python3 tests/test_roots.py 60         # digits
python3 tests/test_inf.py 50
python3 tests/test_pow.py 50
python3 tests/test_hol.py 40
python3 tests/test_exact_tail.py 60
python3 tests/test_mat.py 40           # matrix atoms (also 200 digits in run_all.sh)
python3 tests/test_local.py 40         # atoms normalised at a singular base point (2.5)
math -script tests/test_mma.m          # and test_mma2.m ... test_mma10.m
```
