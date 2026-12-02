# Numerical verification for the errors-and-erasures bounds

These files verify the numerical claims in the paper *From erasures to
errors: What erasure capacity and minimum distance guarantee for binary
linear codes*.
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

## Rate one half at 6.2050828% flips on the BSC (end of Appendix B)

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

## Bounds with minimum distance at rate one half (Table 1)

```sh
python3 verify-distance-table.py
```

The script checks the remaining entries of Table 1: the erasure-only
entries from the closed-form bound, the guarantees and counterexamples
for minimum distance alone, the guarantees at 6.76% and 5.32% from
Section 3.3, the 6.90% guarantee on the BSC from Appendix C, and the
counterexamples with both assumptions from Section 4. It runs in well
under a second. A successful run prints

```text
Verified the erasure-only envelope, both distance-only rows, and the joint decoding bounds and counterexamples.
```

All three scripts use `verification_common.py` for interval arithmetic.
Endpoints and algebraic operations are rational. Logarithms and exponentials
are bounded outward using Python's `decimal` module. The searches propose
comparison parameters, and the interval calculations verify the bounds for
those parameters. [METHOD.md](METHOD.md) gives the details.
