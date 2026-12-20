# FrobInt 2.7.0rc1

[Open the 21-page manual (PDF)](FrobInt.pdf) · [Installation](../README.md#installation) · [Example gallery](../examples/) · [Mathematical reference](reference.md)

Download the PDF and open it in a PDF reader to use the clickable contents, bookmarks and links to source files. For a first calculation, follow the Python or Mathematica examples below.

| Task | PDF pages | Examples and reference |
|---|---|---|
| Install and check a known value | 2–3 | [Python](../examples/quickstart.py) · [Mathematica notebook](../examples/FrobInt.nb) · [Wolfram script](../examples/quickstart.m) |
| Choose letters, branches and singular endpoints | 4–8 | [Branches](manual/examples/first.m) · [Algebraic letters](manual/examples/letters.m) |
| Differentiate symbolic integrals or solve a system | 9–10 | [Identities](../examples/properties.m) · [Elliptic system](manual/examples/first.m) |
| Define a period and reuse an expansion | 11–14 | [Period](manual/examples/period.py) · [Python](manual/examples/reuse.py) · [Wolfram](manual/examples/reuse.m) |
| Check precision and compare timings | 15–17 | [Accuracy check](manual/examples/check.py) · [Benchmarks](../benchmarks/) · [Measurements](manual/results/measurements.json) |
| Check cancellation and interpolation | 18–19 | [Pole of order 20](manual/examples/endpoint.py) · [Dilogarithm on a square](manual/examples/rectangle.py) · [Results](manual/results/checks.json) |
| Find options and troubleshoot | 20–21 | [Common issues](../README.md#troubleshooting) · [All manual scripts](manual/examples/) |

Run the examples from the root of this checkout. The pole example requires the native worker.

See the [source and run instructions](manual/README.md) for individual commands.
