"""Check the three singular values outside the shared centered coordinates."""
import csv
import math
import sys
import numpy as np


def compressed_norm(svals):
    t = svals**2
    return np.max(abs(16*t*(1-t)*(t-.25)))


def one(n, rng, direct):
    s = n//2
    images = rng.permutation(n)
    inv = np.argsort(images)
    ix = np.array([n-2,n-1])
    moved = images[ix]
    pre = inv[ix]
    overlap = np.count_nonzero(images[:s] < s)
    if overlap == 0 or overlap == s:
        raise ValueError("Degenerate bulk overlap in chosen test sizes")
    sigma = 1-overlap/s
    normal = math.sqrt(overlap*sigma)
    def local(pair):
        h = pair < s
        total = (int(h[0])-int(h[1])) / math.sqrt(2)
        norm2 = np.count_nonzero(h)/2 - total**2/s
        coeff = -(overlap/s)*total/normal
        return coeff, math.sqrt(max(0, norm2-coeff**2))
    ax, ap = local(moved)
    by, bp = local(pre)
    ef = .5*(int(ix[0]==moved[0])-int(ix[0]==moved[1])
              -int(ix[1]==moved[0])+int(ix[1]==moved[1]))
    small = np.array([[sigma,0,ax],[0,0,ap],[by,bp,ef]])
    result = compressed_norm(np.linalg.svd(small,compute_uv=False))
    if direct:
        b = np.zeros((n,n))
        b[:s,:s] = np.eye(s)-1/s
        b[np.ix_(ix,ix)] = [[.5,-.5],[-.5,.5]]
        ub = b[np.ix_(inv,inv)]
        eigs = np.linalg.eigvalsh(b @ ub @ b)
        assert abs(np.max(abs(16*eigs*(1-eigs)*(eigs-.25))) - result) < 2e-12
    exceptional = bool(np.intersect1d(moved,ix).size)
    split = np.count_nonzero(moved<s)==1 or np.count_nonzero(pre<s)==1
    return result, exceptional, split


def main():
    rng = np.random.default_rng(71882612)
    writer = csv.writer(sys.stdout)
    writer.writerow(("N","trials","class","count","frequency","mean_norm","median_norm",
                     "q95_abs_error_to_limiting_class_value"))
    for n,trials in [(96,1500),(1024,3000),(8192,3000),(65536,1500)]:
        groups = {"local supports meet":[],"no split":[],"split":[]}
        for rep in range(trials):
            v,exceptional,split = one(n,rng,n==96 and rep<64)
            groups["local supports meet" if exceptional else "split" if split else "no split"].append(v)
        for label,vals in groups.items():
            if not vals:
                continue
            a = np.array(vals)
            err = "" if label=="local supports meet" else np.quantile(abs(a-int(label=="split")),.95)
            writer.writerow((n,trials,label,len(vals),len(vals)/trials,a.mean(),np.median(a),err))


if __name__ == "__main__":
    main()
