# Sun’s conjecture for five equal parts

This package accompanies the computer-assisted proof in **Sun-m5-proof.pdf**.
For every positive integer N the conclusion is that

    P_N(x) = sum_{k=0}^N (5k)! / (k!)^5 * x^k

is irreducible over the rational numbers. The PDF states the mathematical
reductions, all constants and the finite checks. The source and data let
you reproduce the checks without any network queries once the dependencies
are installed.

For N above 10 billion, the proof bounds the degree of the smaller
factor by 11,999, then uses power sums through index 3,125. The final
5-adic obstruction applies to every positive degree below 15,625.

## Reproduce the verification

Use a recent Python 3 (tested on 3.12), python-flint 0.9.0, and a C++17
compiler such as Clang or GCC on a 64-bit system. On macOS or Linux,
start in the extracted directory containing this README.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B run_checks.py
```

The last command runs the determinant estimates, the table consistency
checks, the coverage through 10 billion, the lattice computation and the
grid computation with the supplied prime data. It stops on any failure.
It uses a temporary directory for compilation and for the grid input.
Use `--cxx clang++` to choose a compiler. With the supplied tables the run takes
several minutes on the development machine.

For full reproduction, including a new construction and comparison of
all 5,870 finite-field records and the supplementary cross-checks, run

```sh
python3 -B run_checks.py --rebuild --jobs 3 --samples --cross-checks
```

This also checks every proposed irreducible factor in the new construction
using Rabin’s test. Rebuilding the tables can take several hours, depending
on hardware and parallelism. The number of jobs controls only this step.
Lower it to reduce CPU use. The optional `--samples` flag adds independent examples for the
Newton polygons and local computations. The proof does not depend on the
outcomes of those examples. The `--cross-checks` flag runs the four
supplementary programs described below.

## What each program proves

| Section | File | Role |
|---|---|---|
| 1, 3 | `det_check.py` | Checks numerical inequalities using rational arithmetic and Arb enclosures. |
| 3.7 | `audit_det.py` | Checks the integrated weight by summing at right endpoints on an independent mesh. |
| 2 | `verify.py` | Checks possible rational factor degrees at every N from 2 through 10,000,000,000, using interval certificates where possible. |
| 2, 4 | `rabin.py` | Verifies finite-field irreducibility by modular composition, powering and gcd computations. |
| 4 | `prime_table.py` | Computes the prime data by the factorial-ratio recurrence, factorization, power series and ranks. |
| 4 | `recheck.py` | Constructs the same records from modular factorials, checks the factors and trace identities and forms the shifted matrices by a second convolution. |
| 4.2 | `trace_check.py` | Proves the first 32 power-sum equalities, using LLL to find bases followed by exact integer inequalities. |
| 4.3, 4.4 | `intervals.py`, `intervals.cpp` | Prepares rigorous fixed-point bounds, checks every credited cell range and proves the remaining identities through index 3,125 and the restriction on the multiplier. |
| 4 | `audit_data.py` | Compares all fixed-point logarithms with integer series bounds and checks row spaces and all shifted ranks using up to 32 columns. |
| 4.4 | `audit_grid.py`, `audit_grid.cpp` | Independently traverses the same real intervals in reverse order and checks all minimum weights and locations. |
| 2 | `second_finite.py`, `second_finite.cpp` | Proves the finite range again using odd cycles, a separate construction of G, right-to-left lower hulls and full-degree reductions. |
| 4.2 | `dual_check.py` | Verifies four independent integer linear forms and explicit prime products through moment 32. |
| 2, 5 | `audit_finite.py`, `audit_local.py` | Compares the formulas with direct lower hulls and lifted factors. These are supplementary checks. |

The mathematical arguments in the paper are essential. In particular,
the determinant and the 5-adic proposition are proved symbolically.
Testing a finite number of polynomials by itself would not settle the
statement for all N.

## Rebuilding or inspecting the table

Each line of `primes-*.jsonl` is a JSON array

    [p, r, rows, b, excluded]

where p is a prime from 7 to 58,000, r is the number of distinct
irreducible factors of the reciprocal of H_p, rows are their power-sum
rows through index 32 in reduced row echelon form, b is the largest
degree occurring with multiplicity one (zero if absent), and excluded
lists the positive top digits through min(1800, floor(p/5) - 1) that fail
the shifted rank test. The code
can also mark a record unusable by setting its last entry to null.
The four files are disjoint. Their union contains all the required primes.

For a serial reconstruction by the primary method, copy the Python files
to an otherwise empty working directory and run the following command
there, using the same environment.

```sh
python3 -B prime_table.py primes-all.jsonl 7 58000
```

Use the new table in that directory in place of the four files. Do not
put duplicate records into the same directory. Both builders append a
complete JSON line after each prime, so an interrupted build can resume
if the last line is complete. Both accept a stride and offset as their
last two arguments to split the work. In the original directory, the
following pair of commands uses the second construction and compares
it with the four supplied files.

```sh
python3 -B recheck.py independent.jsonl 58000
python3 -B recheck.py --compare 58000 independent.jsonl
```

## Expected results

- Exactly 493 indices use a single-digit or full-degree reduction,
  585,765 use the two-digit test and 9,999,413,741 lie in 2,443,262
  three-prime intervals. The degree-one case is immediate.
- The normalized logarithm of a nonzero integer determinant would be
  above 6.056 and below 6.015 for degrees from 12,000 to 29,999. It
  would be above 5.979 and below 5.679 for larger degrees.
- All 96,977 unit intervals of log N pass the lattice check. Lattice
  dimensions may vary if a different LLL version chooses different bases.
  Only the exact final checks determine success.
- The eight rows of the grid table in Section 4.4 together examine
  92,042,000 cells. The individual minima are in `checks/intervals.log`.
- In the prime data, 590 of the 9,493,883 shifted rank tests fail and are
  omitted. The remaining records give the required coverage.

## Supplementary checks

The supplementary programs are also runnable separately.

```sh
python3 -B audit_det.py
python3 -B second_finite.py
python3 -B dual_check.py
python3 -B audit_grid.py
```

The two programs that compile C++ accept `--cxx` and, where supported,
`--sanitize` to enable the undefined behavior sanitizer.

- The independent prime sum gives a lower bound of 6.071194180 for
  the main term in Section 3.7 using only integer and rational operations.
- The second finite implementation recovers G using
  (a_(p+j)/a_p - a_j)/p modulo p and checks both required gcds.
  It detects odd cycles of disjoint degree sets. It handles 9,998,947,479
  indices by this method, 1,052,027 by the polygon test at individual
  indices and 493 by reductions at primes greater than 5N.
- For each cell the linear-form check selects primes whose allowed row
  spaces admit four short orthogonal vectors modulo those primes.
  It checks the congruences, nonzero determinant and strict size bound
  directly. The run used 88,347 whole cells, 17,259 half cells and
  two quarter cells.
- The grid audit uses high-precision decimal logarithms, checks each
  minimum cell directly and recomputes all range sums in reverse order.
  The main verifier also tests its logarithms against integer bounds.
- With `--samples` the runner checks 633,941 lower hulls and 44,850
  pairs of progressions. The separate local test lifts the two factors
  of the exceptional pair in 213 examples. It also checks 19 products
  of groups below or above a power of 5. These tests include K = 3,125.

## Source, logs and file integrity

The LaTeX entry point is `proof.tex`. Run pdfLaTeX three times using a
TeX distribution with the newtx fonts and the packages named in the
preamble. The PDF includes source links for the explicit prime estimates.
The `checks/` directory contains execution logs. Wall times vary.

To check the distributed file digests on macOS, run
`shasum -a 256 -c SHA256SUMS` in this directory. On Linux, the corresponding
command is `sha256sum -c SHA256SUMS`.
