# Two partial bounds for Erdős problems on Sidon sets

Prepared at the request of Juan Sebastian Prieto · 24 December 2026

**Neither open problem is settled.** The notes concern unconditional inequalities. Their numerical certificates use integer arithmetic, not floating-point optimization. No human verification or claim of established priority is implied.

## [#153: mean squared gaps](GAPS.md)

For an integer Sidon set of size $n$, write the distinct sums in increasing order, including doubles. Divide the sum of squared consecutive gaps by the number of sums. The lower limit of the minimum of this quantity is **at least 30.14**. The question asks if it tends to infinity. No such claim is made, and 30.14 is not asserted for each small $n$.

The proof uses a four-site count of short differences and a weighted integral inequality. Compare [Davis with Codex, 22.13](https://github.com/1337isnot1337/solved-conjectures/blob/4cd55bbef810c29d2db17d790ceea617d0461156/research/erdos-153-sidon-gaps/TWO-ENDPOINT-BUDGET.md).

## [#1194: finite prefixes of unique differences](PREFIX.md)

If each distance from 1 through $N$ occurs exactly once in a finite integer set of diameter $D$, then

```math
D+N+1>0.962991\,[N(N+1)(N+2)]^{2/5}.
```

[Bitmatico](https://erdosproblemaday.com/submission/vg7uqx) proved 0.9616 and anticipated the improved constant numerically. We prove the sharp auxiliary variational inequality, not sharpness of the ruler bound. If differences stay unique through the short extra range specified in the note (in particular for Sidon sets), [Johnson's Fourier test](https://github.com/alchemist2014/left-to-solve-research/blob/a4791c86ce44ba723fb17c501622f55bb21dd598/additive/unique-sums-and-sidon-sets/differences/differences.pdf) gives, in combination with that inequality, $D\ge(0.965571-o(1))N^{6/5}$. This does not improve the known order of the infinitely-often lower bound for the original infinite problem.

## Reproduce

In Python 3.10+ with assertions enabled, run:

```sh
python3 -I check153.py
python3 -I check1194.py
```

[Gap certificate](check153.py) · [Length and Fourier certificate](check1194.py) · [Research log and attribution](RESEARCH.md)

Neither script needs imports, data files, a solver, or network access. The finite enumerations are additional consistency tests; the exact certificate inequalities are part of the proofs. AI agents developed and wrote the notes and code, checked the references and carried out the tests and internal reviews. The numerical Fourier data in the second checker are from Johnson's Appendix A.
