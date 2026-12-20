# FrobInt example gallery

Start with the [installation guide](../README.md#installation). Only the final row in the table requires the [C++ worker](../README.md#optional-c-worker).

**Python.** From the repository root with the virtual environment active, run `python examples/quickstart.py` and then `python examples/bubble.py`.

**Mathematica.** Open [FrobInt.nb](FrobInt.nb) from the local `examples/` folder and evaluate the cells in a fresh kernel. The notebook finds the `.venv` directory one level above it. Five checks should return `True`.

| Question | Example | Independent check |
|---|---|---|
| How are letters ordered? | [Wolfram notebook](FrobInt.nb), [Wolfram script](quickstart.m), [Python script](quickstart.py) | $-\operatorname{Li}_2(1/2)$ |
| How can I integrate a one-loop Feynman parameter? | [Equal-mass bubble](bubble.py), [notebook section 3](FrobInt.nb) | Analytic answer below threshold |
| How does a pole prescription affect the imaginary part? | [Notebook section 5](FrobInt.nb), [Python](../docs/manual/examples/check.py) | $\pm i\pi$ |
| How do I define a period by its differential equation? | [Python](../docs/manual/examples/period.py) | $K(2/3)-K(1/4)$ |
| How do I differentiate, reduce or expand a word? | [Properties](properties.m) and [syntax](syntax.m) | Kernel and differential identities |
| How do I expand a coupled system in the regulator? | [Wolfram](../docs/manual/examples/first.m) | Elliptic system with a commuting regulator term |
| How can I reuse one expansion? | [Wolfram](../docs/manual/examples/reuse.m) and [Python](../docs/manual/examples/reuse.py) | $\log^2(1+x)/2$ and a saved expansion. Requires the native worker. |

## A finite two-point function

Use the scalar two-point convention with the factor $1/(i\pi^{D/2})$ in the loop measure. Consider two equal internal masses $m>0$ with $r=s/m^2$ below the pair-production threshold. At order $\epsilon^0$ in $D=4-2\epsilon$ the subtraction removes the ultraviolet pole and the scale-dependent constant.

$$
B_0(s;m^2,m^2)-B_0(0;m^2,m^2)
=-\int_0^1\mathrm{d}t\,\log[1-r t(1-t)] .
$$

Since $P(t)=1-rt(1-t)$ satisfies $P(0)=1$, the inner letter $\mathrm{d}\log P$ integrates to $\log P(t)$. The outer kernel is one. At $r=2$ the call is

```wolfram
-FrobInt[{ker[1], dlog[1 - 2 t (1 - t)]}, {t, 0, 1}, "Digits" -> 40]
```

For the analytic check, substitute $u=2t-1$ and integrate $\log(u^2+\beta^2)$ by parts with $\beta=\sqrt{4/r-1}$. The finite answer for $0<r<4$ is $2-2\beta\arctan(1/\beta)$. At $r=2$ it is $2-\pi/2=0.42920367320510338\ldots$.

```bash
python examples/bubble.py
```

The script checks $r=1,2,3$ at 40 requested digits. Above threshold a continuation prescription is needed. The example deliberately stays below threshold.
