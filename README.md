# A random permutation and a deterministic projection with free joint moments whose mixed norm does not concentrate

Yitzchak Shmalo, December 2026.

DOI: https://doi.org/10.5281/zenodo.24845720

Van Handel notes that a counterpart, for random permutation matrices, of the theorems of Male and of Collins and Male
on the joint strong convergence of random and deterministic matrices remains open. Let U be a uniformly random N x N
permutation matrix acting on the orthogonal complement of the constant vector. The paper constructs deterministic
projections B_N whose relative rank tends to 1/1024, such that (U, B_N) converges in joint *-moments to a free pair of
a Haar unitary and a projection of trace 1/1024. For a single projection, strong convergence only means that the
relative rank converges to a number in (0,1), so B_N converges strongly as well. Yet the norm ||B_N U B_N|| is at most
3/7 with probability tending to e^(-1), and at least 1 - 1/floor(sqrt N) with probability tending to 1 - e^(-1). So
free joint moments, together with strong convergence of the deterministic input, do not imply convergence in
probability of the mixed norms. The paper also gives an explicit example in which adding a single rank-one projection
changes the limit law of a mixed norm from the point mass at 0 to the Bernoulli law with parameter 3/4. Finally, the
positive statement does hold once the deterministic matrices are written in an independent Haar-random basis.

## Files

- `main.tex`, `main.pdf`: the paper.
- `code/check_projection.py`, `code/check_rank_one.py`: numerical checks of the two examples, with their output in
  `code/expected_output/`; see `code/README.md`. Python 3 and NumPy.

## License

Text: CC BY 4.0. Code: MIT.
