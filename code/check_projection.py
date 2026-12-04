"""Test a Poisson collision and the singular norm of the full compression."""
import csv
import math
import sys
import numpy as np


def basis(n, m, d, rng):
    # An orthonormal Helmert basis of centered vectors supported on the first m coordinates.
    localized = np.zeros((n, m - 1), dtype=complex)
    for j in range(1, m):
        localized[:j, j-1] = 1 / math.sqrt(j*(j+1))
        localized[j, j-1] = -j / math.sqrt(j*(j+1))
    dense = rng.standard_normal((n,d)) + 1j*rng.standard_normal((n,d))
    dense -= dense.mean(axis=0)
    dense = np.linalg.qr(dense, mode="reduced")[0]
    # Gram-Schmidt of the two spaces, leaving the localized basis unchanged.
    extra = dense - localized @ (localized.conj().T @ dense)
    extra = np.linalg.qr(extra, mode="reduced")[0]
    combined = np.column_stack((localized, extra))
    assert np.linalg.norm(combined.conj().T @ combined - np.eye(combined.shape[1])) < 1e-10
    assert np.linalg.norm(combined.sum(axis=0)) < 1e-10
    return localized, dense, combined


def norm(a):
    return float(np.linalg.svd(a, compute_uv=False)[0])


def main():
    writer = csv.writer(sys.stdout)
    writer.writerow(["N","m","d","trials","hits","frequency","binomial_se","mean_norm",
                     "min_norm","max_norm","max_dense_norm"])
    rng = np.random.default_rng(71882026)
    for n, trials in [(1024,400),(2048,400),(4096,300)]:
        m, d = math.isqrt(n), max(1,(n-1)//1024)
        loc, dense, b = basis(n, m, d, rng)
        # Only the touched rows of the sparse basis are needed for products.
        l = loc[:m].real
        extra = b[:,m-1:]
        groups = {i:[] for i in (0,1,2)}
        for rep in range(trials):
            perm = rng.permutation(n)
            inv = np.argsort(perm)
            chosen = np.flatnonzero(perm[:m] < m)
            overlap = len(chosen)
            top = l[chosen].T @ l[perm[chosen]]
            mixed = np.block([[top, l.T @ extra[perm[:m]]],
                              [extra[inv[:m]].conj().T @ l, extra.conj().T @ extra[perm]]])
            value = norm(mixed)
            if rep < 3:
                assert abs(value-norm(b.conj().T @ b[perm])) < 1e-10
            assert overlap == 0 or value >= 1-1/m-1e-10
            assert overlap < 2 or abs(value-1) < 1e-10
            groups[min(2,overlap)].append((value,norm(dense.conj().T @ dense[perm])))
        for h, rows in groups.items():
            vals, dense_norms = np.array(rows).T
            f = len(rows)/trials
            writer.writerow((n,m,d,trials,("0","1",">=2")[h],f,
                             math.sqrt(f*(1-f)/trials),vals.mean(),vals.min(),vals.max(),
                             dense_norms.max()))


if __name__ == "__main__":
    main()
