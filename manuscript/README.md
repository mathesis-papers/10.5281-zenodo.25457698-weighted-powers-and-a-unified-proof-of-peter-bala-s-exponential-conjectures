# Weighted powers and a unified proof of Peter Bala's exponential conjectures following Prizmic, Volkopat and Squee451

Haobo Ma and Wenlin Zhang. The note is licensed CC BY 4.0.

## Build

From this directory run `tectonic note.tex` with Tectonic 0.17.0, or run
`pdflatex note.tex` twice. The bibliography is in `note.tex`.

## Mathematical coverage

The written proof gives the bivariate exponential identity, Bala's three
specializations, and related generating-function identities. The Lean declaration
[`BalaA119370Exponential.result`](https://github.com/the-omega-institute/trureturing/blob/6bfc394bbd5147de839dd2116b985b438fcae8cf/D5/S3/Combinatorics/PowerSeries/BalaA119370Exponential.lean#L340)
proves the A119370 exponential identity, the normalized branch equality,
and the coefficientwise interpretation of the logarithm and exponential.

Run `python3 check_coefficients.py` (Python 3.10+) to compare degrees 0–100
using exact rational arithmetic, including the first eight terms of the four
OEIS entries. For a further comparison with the [A119370 b-file](https://oeis.org/A119370/b119370.txt),
save that file locally and run `python3 check_coefficients.py --bfile b119370.txt`.
These are finite comparisons; the proofs apply to all coefficients.

The checker also compares the weighted formula with powers of the recursively defined series in degrees 1–36, for powers 1–6 and weights −2, 0, 1 and 3.
