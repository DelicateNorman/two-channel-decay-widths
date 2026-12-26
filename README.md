# Two decay channels for equally spaced modes

[Research note](proof.pdf) · [Derivations and checks](audit.md) · [Pole comparison](widths.png)

The target is the constant term in π divided by the best narrowest two-channel decay rate, after subtracting log n. We propose an interval, an expansion for one channel and a finite spectral realization criterion. We do not know whether the alternating split attains the two-channel constant.

## Reproduce

Run `sh run.sh` here. Compare with [output.txt](output.txt). Tested with Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0 and mpmath. The figure uses NumPy and Matplotlib. Run `python3 -B figure.py` before compiling proof.tex with pdfLaTeX and newtx.

## Testing two-channel designs

Run `python3 -B certificate.py examples.json` with a nonempty JSON array. Each record has exactly five fields. Numbers may be integers or rational strings in the syntax of Python fractions.Fraction.

- `A` and `B` are arrays of coefficients in descending order. Use the candidate pole polynomial A(z) + i√r B(z) with A monic of degree n ≥ 3 and B of lower degree. Frequencies are centered at zero. No symmetry of the pole list is required.
- `r` is a positive rational scale, unrelated to the number of channels in the paper. The criterion always uses two channels.
- `k` is a positive rational target multiplier.
- `all_equal` is a Boolean. True requires every pole to be exactly −i k√r. False requires every pole to have amplitude decay rate strictly greater than k√r.

The program tests positive residues and exact nonnegativity of the discriminant by real polynomial root counting. These give a real two-channel realization by Section 3. It then verifies the claimed widths by coefficient identities or the Routh–Hurwitz test of Section 14. Only finite trials are checked. The program does not compute global optima or decide the limiting problem. A pole directly on the target line fails the strict test.

## Further files

- constants.py brackets the reciprocal-gamma integral constant and its first correction.
- edge.py uses integer arithmetic to certify six one-channel inverse-polynomial brackets. The strict lower trial is a feasible rate. The upper test excludes rates strictly greater than the upper endpoint.
- controls.py tests failures and exact sign classification.
- direct.py reconstructs explicit channel matrices for the small examples and integrates the secant kernel on the real line.
- log.md and actions.jsonl record selected development steps.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
