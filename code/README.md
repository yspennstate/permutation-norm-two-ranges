# Scripts for "A random permutation and a deterministic projection with free joint moments whose mixed norm does not concentrate"

Repository: https://github.com/yspennstate/permutation-norm-two-ranges

Requirements: Python 3 and NumPy. Both scripts use fixed seeds and write CSV to standard output. Run them with one
BLAS thread so that the random draws and the printed numbers are reproducible:

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python check_projection.py > projection.csv
python check_rank_one.py   > rank_one.csv
```

The files in `expected_output/` are the outputs of these two commands. Re-running both with Python 3.12 and
NumPy 2.5.5 gave the same output: identical for `check_rank_one.py`, and identical up to the last printed digit
of some floating-point values for `check_projection.py`.

## `check_projection.py` (Theorem 1.1, Section 4)

For N = 1024, 2048 and 4096 it builds one projection B onto E + R. Here E is the space of vectors supported on the
first m = ⌊√N⌋ coordinates with coordinate sum zero (Helmert basis), and R is the span of d centered complex Gaussian
vectors (a Haar-random d-dimensional subspace of the constants-orthogonal space H). The script uses
d = max(1, ⌊(N−1)/1024⌋). This equals the paper's d = ⌊n/1024⌋ at N = 2048 and 4096. At N = 1024 the paper's
formula gives d = 0 and the script uses d = 1. B stays fixed while the script draws 400, 400 and 300 uniform
permutations. For each permutation it computes ‖BUB‖ in an orthonormal basis of ran B that contains the basis of E.
For the first three permutations at each size it compares this value with a direct dense computation. It asserts
the bounds of Lemma 4.3: ‖BUB‖ ≥ 1 − 1/m when there is a collision (c_π ≥ 1), and ‖BUB‖ = 1 when c_π ≥ 2.

It prints one CSV row per size and collision class, with the columns

| column | meaning |
|---|---|
| `N`, `m`, `d` | size, ⌊√N⌋, dimension of R |
| `trials` | number of permutations drawn at this size |
| `hits` | collision class: `0`, `1` or `>=2` (the value of c_π = \|S ∩ π(S)\|) |
| `frequency`, `binomial_se` | fraction of permutations in the class and its binomial standard error |
| `mean_norm`, `min_norm`, `max_norm` | mean, minimum and maximum of ‖BUB‖ over the class |
| `max_dense_norm` | maximum of ‖RUR‖ over the class |

For comparison: the limit of the frequency of class `0` is e^{−1} ≈ 0.3679 (Lemma 4.4). At N = 4096 the script
prints the frequency 0.3467 for class `0`, with ‖BUB‖ in [0.1388, 0.1662] (below 3/7). The other two classes print
0.4033 with ‖BUB‖ in [0.98438, 0.98443] (the bound 1 − 1/m is 0.984375) and 0.25 with ‖BUB‖ = 1 to machine
precision. Run time: a few seconds.

## `check_rank_one.py` (Theorem 1.3, Section 5)

For N = 96, 1024, 8192 and 65536 it draws 1500, 3000, 3000 and 1500 uniform permutations. With s = ⌊N/2⌋,
F the centered projection on {1,…,s}, e = (e_{N−1} − e_N)/√2 and F' = F + ee*, it computes
‖g(F'UF'U*F')‖ with g(t) = 16t(1−t)(t − 1/4). The computation uses a 3×3 matrix built from the formula of
Lemma 5.3(b): σ = 1 − h/s, the components of Ff and Ge along and orthogonal to p and q, and the term ⟨f,e⟩ when
the supports of e and f meet. For the first 64 permutations at N = 96 it compares the result with a dense
eigenvalue computation (tolerance 2·10⁻¹²). The script stops with an error if h = 0 or h = s. These values do not
occur for the fixed seed.

It prints one CSV row per size and class, with the columns

| column | meaning |
|---|---|
| `N`, `trials` | size and number of permutations |
| `class` | `split` (the event S_N of Lemma 5.4: exactly one of π(N−1), π(N) lies in {1,…,s}, or exactly one of π⁻¹(N−1), π⁻¹(N) does); `no split`; or `local supports meet` (π({N−1,N}) meets {N−1,N}, which is excluded from the other two classes) |
| `count`, `frequency` | number and fraction of permutations in the class |
| `mean_norm`, `median_norm` | mean and median of ‖g(F'UF'U*F')‖ over the class |
| `q95_abs_error_to_limiting_class_value` | 95% quantile of \|norm − 1\| on `split` and of \|norm − 0\| on `no split` (empty for `local supports meet`) |

For comparison: the limit of the split frequency is 3/4 (Lemma 5.4). At N = 65536 the script prints the split
frequency 0.7533 (1130 of 1500), with median norm 1.0000004 on `split` and 0.0042 on `no split`. Run time: about
three minutes, mostly for drawing permutations of size 65536.
