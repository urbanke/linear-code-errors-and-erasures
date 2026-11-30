# Numerical verification for the errors-and-erasures bounds

These files verify the numerical claims in the paper *Decoding binary linear
codes with errors and erasures: What follows from erasure decoding alone?*
Run the commands below from this directory with Python 3 and the standard
library. Use the default Python settings so that assertions remain active.

## Explicit lower bound for all flip probabilities (Appendix B)

```sh
python3 verify-uniform-envelope.py
```

The script checks the constants used near zero and one half, then verifies
the bound on subintervals covering the remaining range. It can take several
minutes. A successful run prints

```text
Verified 25721 intervals, both tails, and both uniform envelopes.
```

The two envelopes in the output are the bound used in Appendix B and an
additional bound checked on the same intervals.

## Rate one half at 6.2050828% flips on the BSC (Appendix A)

```sh
python3 verify-current-table.py
```

The script uses 768 successive comparisons for this example. The fraction
on the second line equals 0.5000000013712399624344. Because it exceeds
one half, the example satisfies the strict rate inequality in the paper.
A successful run prints

```text
Verified the one-step 6.122% guarantee.
Rate-half retention lower bound: 625000001714049953043/1250000000000000000000
Verified all 14 achievability entries and all 15 counterexample entries.
```

The counts on the last line refer to the examples listed in the script.

Both scripts use `verification_common.py` for interval arithmetic.
Endpoints and algebraic operations are rational. Logarithms and exponentials
are bounded outward using Python's `decimal` module. The searches propose
comparison parameters, and the interval calculations verify the bounds for
those parameters. [METHOD.md](METHOD.md) gives the details.
