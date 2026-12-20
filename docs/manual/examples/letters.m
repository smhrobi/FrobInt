(* More kernels and comparisons, without the native worker. *)
Get[FileNameJoin[{Directory[], "mathematica", "FrobInt.wl"}]];
Print[$Version];
Print[FrobInt[{{0, 1}, {1, 0, 1}}, {t, 0, 1/2}, "Digits" -> 40]];
Print[FrobInt[{ker[EllipticK[t]], -1}, {t, 0, 1/2}]];
Print[FrobInt[{ker[u]}, {t, 0, 1/2},
              "Algebraic" -> {u -> {u^3 + t u + 1, -1}}]];
Print[FrobInt[{0, 0}, {t, 0, 1/2}]];
Print[FrobInt[{-1}, {t, 0, 1/2, 1}, "AllPoints" -> True]];
Print[FrobIntRoot[t, {t, 1, I, -1, -I, 1}]];
Print[FrobIntShuffle[FrobInt[{0}, {t, 0, x}] FrobInt[{1}, {t, 0, x}]]];
Print[FrobIntKernelReduce[ker[1/((t + 1) (t + 2))], t]];
Print[FrobIntReduce[FrobInt[{ker[1/((t + 1) (t + 2))]}, {t, 0, x}]
                    - FrobInt[{-1}, {t, 0, x}] + FrobInt[{-2}, {t, 0, x}]]];
Print[FrobInt[{dlog[x y], dlog[1 - x y]}, {{x, y}, {0, 0}, {2/3, 3/4}}]];
FrobIntQuit[];
