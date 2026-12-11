# Salem's construction with exponent at least three does not go below Lehmer's number

Timothy Alec Salem, 11 December 2026. Preprint, not refereed. Prepared with the assistance of an AI system
(Claude, Anthropic), as stated in the acknowledgement of the paper.

Paper: [`salem_exponent_three.pdf`](salem_exponent_three.pdf) (10 pages).
Archived on Zenodo: [doi:10.5281/zenodo.25092718](https://doi.org/10.5281/zenodo.25092718).

To cite: T. A. Salem, *Salem's construction with exponent at least three does not go below Lehmer's number*,
preprint, Zenodo (2026), doi:10.5281/zenodo.25092718.

## Statement

Let `P` be the minimal polynomial of a Pisot number and `P*(z) = z^deg(P) P(1/z)`. Salem's construction produces
Salem numbers as roots of `z^m P(z) ± P*(z)`; D. W. Boyd proved in 1977 that every Salem number is obtained with
`m = 1`.

* **Theorem 1.** For every integer `m >= 3`, every real root `> 1` of `z^m P(z) + P*(z)` or of
  `z^m P(z) - P*(z)` is at least Lehmer's number `1.17628081825991...`. Equivalently, the Mahler measure of
  `z^m P ± P*` is `1` or at least Lehmer's number. Equality holds exactly for `(z^3 - z - 1, m = 8)`,
  `(z^7 - z^5 - z^4 - z^3 - z^2 - z - 1, m = 4)` and `(z^8 - z^6 - 2z^5 - 2z^4 - 2z^3 - 2z^2 - 2z - 1, m = 3)`,
  with the sign `-`.
* **Theorem 2.** The pairs `(P, m)`, `m >= 3`, with a root in `(1, 1.3]` are exactly 39 pairs; they give 14 Salem
  numbers (Table 1 of the paper, [`logs/table_m_ge_3.json`](logs/table_m_ge_3.json)). For `m = 3` this completes
  the computation of D. W. Boyd, *Pisot and Salem numbers in intervals of the real line*, Math. Comp. 32 (1978),
  1244-1260, who treated `[1.1, 1.3]` and wrote: "For m = 3, we could not deal with the entire interval (1,1.3]".
* **Theorem 3.** For `m = 2` there is no root in `[1.0175, 1.125)`; Boyd's list for `[1.125, 1.3]` (576
  polynomials, 41 Salem numbers) is reproduced exactly.

The theory used (the inequalities of Dufresnoy and Pisot, Boyd's Lemmas 2 and 3) is quoted from the literature;
the paper says exactly which statements are used.

## What is not claimed

Nothing is claimed for `m = 1` (which gives all Salem numbers), nor for `m = 2` below `1.0175`. This is not
Lehmer's conjecture, and not the whole of the second problem of R. Salem's book. The preprint arXiv:2509.21402 of
M. Amara announces a much stronger statement (S ∪ T closed); it is cited in the paper, which does not depend on
it.

## Files

* `salem_exponent_three.pdf`, `salem_exponent_three.tex`, `exp3_table.tex` (generated): the paper.
* `code/salem_m.py`: engine A. Exact rational arithmetic, recurrences of Dufresnoy-Pisot, python-flint for
  factorisation and certified root enclosures. `python salem_m.py m beta alpha|none maxdepth`.
* `code/salem_m_b.py`: engine B, independent: no recurrences, fraction-free linear solves at every node.
* `code/check_m3.py`: all checks for `m >= 3` (the two engines, the width formula, the two families on the
  path of `1/(1 - z - z^2)`, a direct exploration of that path, two independent lists of Pisot numbers,
  `m = 4..14`); writes `out/certificate_m3_L24.txt` and `out/table_m_ge_3.json`.
* `code/brute_check.py`: brute force without any theory: 8 678 725 polynomials (degree <= 8 with coefficients in
  `[-3, 3]`, degree 9 with coefficients in `[-2, 2]`), 18 948 certified Pisot polynomials; the pairs found are
  exactly the 24 entries of the table lying in these ranges.
* `code/gen_table.py`: further checks (`13 <= m <= 60`, no cyclotomic cofactor) and the LaTeX table.
* `code/run_m2.py`: the trees for `m = 2` on consecutive intervals. `code/thread_info.py`: data on the path.
* `data/`: two lists of Pisot polynomials compiled earlier by other means, used only for a cross-check.
* `logs/`: the outputs of the runs reported in the paper, and the certificate of the run for `m = 3` (one line
  for each decision of the search).

## Reproduce

Python 3.12 with `python-flint` 0.9.0 and `numpy`.

    cd code
    python check_m3.py 24      # a few seconds; ends with ALL CHECKS PASSED
    python gen_table.py
    python brute_check.py      # about two minutes; ends with BRUTE-FORCE CHECK PASSED
    python run_m2.py 2 13/10 6/5 9/8 11/10 27/25 53/50 21/20 26/25 103/100    # about 15 minutes
    python run_m2.py 2 103/100 41/40 51/50 407/400                            # about 2 hours

## Licence

Code: Apache License 2.0 (`LICENSE`). Paper, tables and logs: Creative Commons Attribution 4.0 International.

## Related

* T. A. Salem, *Salem's construction at a bounded level: limit points and the gap at 1*, Zenodo (2026),
  doi:10.5281/zenodo.24662700.
* Lean 4 proofs about Salem's construction: https://github.com/elezior/salem-lean
