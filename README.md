# Numerical verification for the errors-and-erasures bounds

These files verify the numerical claims in the paper *Decoding binary linear
codes with errors and erasures: What follows from erasure decoding alone?*
They use Python 3 and the standard library. Run them from this directory,
without Python's optimization flags, so the assertions remain active.

```sh
python3 verify-current-table.py
python3 verify-uniform-envelope.py
```

`verify-current-table.py` checks numerical bounds for selected rates,
including the 6.2050828% guarantee at rate one half. The lower bounds use
the successive-comparison theorem. The upper bounds use the counterexample
threshold. The script also checks a one-comparison example at 6.122%.

`verify-uniform-envelope.py` checks the numerical constants used near the
endpoints and verifies the explicit lower bound on the interval between
them. It can take several minutes. For each subinterval, a comparison at its
right endpoint supplies an upper bound on the erasure probability. The test
compares this with the desired bound at the left endpoint. Intervals that do
not pass are bisected until the whole range is covered.

Both scripts use `verification_common.py` for interval arithmetic. Endpoints
and algebraic operations are rational; logarithms and exponentials are
bounded outward using Python's `decimal` module. Searches using ordinary
floating-point or decimal arithmetic propose comparison parameters. The
subsequent interval calculations verify the bounds for those parameters.
The scripts record the comparison choices, rounding rules, and acceptance
tests in executable form. [METHOD.md](METHOD.md) describes them in more
detail.
