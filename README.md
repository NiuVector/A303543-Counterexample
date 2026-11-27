# Counterexample to OEIS A303543

An explicit, independently reproducible 1149-digit counterexample to the Catalan–two-squares conjecture of Zhi-Wei Sun.

## Statement

The conjecture asserts that every integer \(n>1\) can be expressed as

$$n=a^2+b^2+C_k+C_m,\qquad 0\le a\le b,\quad 1\le k\le m,$$

where \(C_k=\binom{2k}{k}/(k+1)\) is the \(k\)-th Catalan number.

See [OEIS A303543](https://oeis.org/A303543).

## Counterexample

The full integer \(N\) is provided in [the certificate](A303543_counterexample_certificate.txt) and [the verification script](verify_a303543.py). Its leading digits are `8250828582778091913959167189133670037...`.

- Decimal digits: 1149
- Maximum Catalan index: 1916
- Candidate pairs with \(C_k+C_m\le N\): 1,836,486
- SHA-256 of the decimal digits (ASCII, no newline): `068b53fdba8cc0bd10867f7d25d1dafcf5772a87c8bea6fd4d978704ac6798f7`

## Verification

Run with Python 3.8+ and SymPy, with assertions enabled (do not use `python -O`):

```sh
python -m pip install sympy
python verify_a303543.py
```

Observed output:

```text
VERIFIED: A303543(N) = 0 for 1149-digit N across all 1836486 pairs (1 <= k <= m <= 1916).
  2-adic obstructions: 1731267 (94.27%)
  Odd prime (q == 3 mod 4) obstructions: 105219 (5.73%)
```

## Proof strategy

Catalan numbers increase strictly for positive indices. The verifier computes them exactly and checks that \(C_{1917}>N\), so only pairs with \(1\le k\le m\le1916\) and \(C_k+C_m\le N\) need to be considered.

For each such pair, put \(X=N-C_k-C_m\). The verifier excludes \(X=0\) and certifies that every positive \(X\) has an odd exponent at some prime congruent to 3 modulo 4. The 2-adic obstruction uses the fact that the odd part of \(X\) is congruent to 3 modulo 4; the odd-prime obstruction directly exhibits a prime with odd valuation. By Fermat's two-square theorem, no such \(X\) is a sum of two integer squares. Hence \(A303543(N)=0\).

The supplied congruences document the Chinese remainder theorem construction. The verifier checks the actual integer without relying on the construction algorithm. This repository establishes a counterexample, not a claim of minimality or priority.

## Files

- `A303543_counterexample_certificate.txt` — full integer, hash, congruences, and extra witness.
- `verify_a303543.py` — exact, standalone verification program.
