"""Regenerate cap axes and pseudo-POVMs from the partition in Appendix D.

Run python3 generate.py --jobs 6 --output generated.json.gz in axis/.
The bisections and groups are read from partition.json. For each group,
seek one K = (2B+P)/3 covering all its boxes. The cap search is exact.
All numerical solutions pass the exact verifier before the file is written.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
from itertools import combinations, permutations, product
import json
from math import sqrt, cos, pi
import os
from pathlib import Path
import time

import verify
from axis_search import find_axis

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
try:
    from highspy import Highs, HighsModelStatus
except ImportError:
    from scipy.optimize._highspy._core import _Highs as Highs, HighsModelStatus


def atom(k):
    """Return reference Bloch vectors and scalar weight bounds for one frame."""
    # Codes have exactly the meaning and ordering in verify.py.
    if k in (6, 112):
        # Two-edge cycles with angles 5 pi/6 and 11 pi/12.
        divisor = 6 if k == 6 else 12
        edge = np.array([[1.0, 0, 0], [-1.0, 0, 0]])
        return edge * (cos(pi / (2 * divisor)) / 2), np.ones(2) * ((divisor - 1) / (2 * divisor))
    if k == 7:
        return (np.array([[1.0, 0, 0], [-0.5, 1 + sqrt(0.75), 0], [-0.5, -1 - sqrt(0.75), 0]]) / 4, np.array([1 / 3, 5 / 12, 5 / 12]))
    if k == 5:
        return (np.array([[2.0, 2.0, 0], [-3, sqrt(3), 0], [1, -2 - sqrt(3), 0]]) / 8, np.array([1 / 4, 1 / 3, 5 / 12]))

    # Code 1 is the orthonormal four-cycle. Codes 2, 3, 4 are three-output
    # constructions. Codes 6 and 112 are two-edge cycles.
    if k == 1:
        return (np.array([[1, 1, 0], [1, -1, 0], [-1, 0, 1], [-1, 0, -1]]) / 4, np.ones(4) / 4)
    if k == 2:
        c, g, a, b = (sqrt(3) / 2, 1.5, 1 / 3, 1 / 3)
    elif k == 3:
        c, g, a, b = (sqrt(0.5), 1 + sqrt(0.5), 1 / 4, 3 / 8)
    elif k == 4:
        c, g, a, b = (1, 1, 0.5, 0.25)
    else:
        raise ValueError('Unknown shape code')
    return (np.array([[2 * c, 0, 0], [-c, g, 0], [-c, -g, 0]]) / 4, np.array([a, b, b]))


def gen(n, kinds):
    """Enumerate placements, omitting permutations equivalent by rotation or reflection."""
    for k in kinds:
        Z, b = atom(k)
        for p in permutations(range(n), len(b)):
            if k == 1 and (p[0] != 0 or p[2] > p[3]):
                continue
            if k in (6, 112) and p[0] > p[1]:
                continue
            if k in (2, 3, 4, 7) and (p[1] > p[2] or (k == 2 and p[0] > p[1])):
                continue
            t = np.zeros((n, 4))
            t[list(p), 1:] = Z
            t[list(p), 0] = b
            yield ((k, p), t)


class LP:
    """Master LP with O(3) column generation.

    Columns are stored as rows of A. The first variable is the minimum
    corner margin. The next variables are mixture weights for B, P and P'
    (t = 0, 1, 2), plus unused scalar weight in B (t = -1). Equalities
    impose three normalizations and B + P = 2P'. The remaining inequalities
    test the projections of 2B + P at the corners of every grouped box.
    """

    def __init__(self, n, kinds):
        self.n = n
        self.desc, ats = zip(*gen(n, kinds))
        self.a = np.array(ats)
        self.edges = list(combinations(range(n), 2))
        self.e = np.zeros((len(self.edges), n, 4))
        for i, (j, k) in enumerate(self.edges):
            self.e[i, j, :2] = 0.5
            self.e[i, k, :2] = [0.5, -0.5]
        self.o = np.concatenate([self.e, self.a])
        self.dirs = self.o[:, :, 1:]
        self.det = np.eye(4 * n)[::4].reshape(n, n, 4)

    def solve(self, corners, eps, maxiter, strategy=4):
        n = self.n
        m = corners.shape[1]
        ng = n*m
        L = 3 + 4*n

        lp = Highs()
        lp.setOptionValue('output_flag', False)
        lp.setOptionValue('threads', 1)
        lp.setOptionValue('primal_feasibility_tolerance', 1e-10)
        lp.setOptionValue('dual_feasibility_tolerance', 1e-10)
        lp.setOptionValue('presolve', 'off')
        lp.setOptionValue('simplex_strategy', strategy)
        rhs = np.zeros(L+ng)
        rhs[:3] = 1
        lb = rhs.copy()
        lb[L:] = -np.inf
        lp.addRows(L+ng, lb, rhs, 0, [], [], [])

        A = np.zeros((1, L+ng))
        A[0, L:] = 1
        seq = [(9, 0, None)]
        mats = [A]

        def add(t, v, tags):
            if len(v) == 0:
                return
            mat = np.zeros((len(v), L+ng))
            if t >= 0:
                mat[:, t] = 1
            mat[:, 3:L] = (-2 if t == 2 else 1)*v.reshape(len(v), 4*n)
            if t != 2:
                mat[:, L:] = ((2 if t != 1 else 1) *
                              (v[:, :, 0, None] - np.einsum('ijk,jhk->ijh',
                                                            v[:, :, 1:], corners))).reshape(len(v), -1)
            mats.append(mat)
            seq.extend(tags)

        for t in (-1, 0, 1, 2):
            add(t, self.det, [(t, -1-i, None) for i in range(n)])

        # Seed each template by alignment with the mean corner directions.
        center = corners.mean(axis=1)
        a, _, b = np.linalg.svd(self.dirs.transpose(0, 2, 1) @ center)
        V = a @ b
        initial = self.o.copy()
        initial[:, :, 1:] = self.dirs @ V
        for t in range(3):
            size = len(self.o) if t == 0 else len(self.e)
            add(t, initial[:size], [(t,j,V[j]) for j in range(size)])

        # Supplement P with all signed coordinate directions to avoid degeneracy.
        for i in range(3):
            for sign in (1, -1):
                D = sign*np.roll(np.eye(3), i, axis=0)
                v = self.e.copy()
                v[:, :, 1:] = self.e[:, :, 1:] @ D
                add(1, v, [(1,j,D) for j in range(len(v))])

        for it in range(maxiter):
            if not mats:
                break
            A = np.concatenate(mats)
            mats.clear()
            obj = np.zeros(len(A))
            b = obj.copy()
            if it == 0:
                obj[0] = -1
                b[0] = -np.inf
            i, j = np.nonzero(np.abs(A) > 1e-12)
            lp.addCols(len(A), obj, b, np.full(len(A), np.inf), len(j),
                       np.cumsum(np.r_[0, np.bincount(i)]), j, A[i, j])
            lp.run()
            if lp.getModelStatus() != HighsModelStatus.kOptimal:
                return -1, None, it
            sol = lp.getSolution()
            score = -lp.getObjectiveValue()
            dual = np.asarray(sol.row_dual)
            y = dual[:L]
            u = dual[L:].reshape(n,m)
            if score > eps:
                return score, [(x,seq[i]) for i, x in enumerate(sol.col_value) if i and x > 0], it
            S = y[3:L].reshape(n,4)
            T = np.column_stack((u.sum(axis=1), -np.einsum('ij,ijk->ik',u,corners)))
            gap = 0
            # The dual scores each new orientation by a matrix inner
            # product. Its maximum over O(3) is the sum of singular values.
            # For P and the midpoint, each matrix has only one nonzero row.
            for t, W in enumerate((S+2*T, S+T, -2*S)):
                z = self.dirs if t == 0 else self.dirs[:len(self.e)]
                M = z.transpose(0,2,1) @ W[:,1:]
                if t == 0:
                    a, r, b = np.linalg.svd(M)
                    vn = r.sum(axis=1)
                else:
                    vn = np.linalg.norm(M[:,0], axis=1)
                val = self.o[:len(z),:,0] @ W[:,0] + vn + y[t]
                top = val.max()
                if top <= 1e-11:
                    continue
                gap += top
                ix = np.flatnonzero(val > max(1e-11, top*.13))
                if len(ix) > 12:
                    ix = ix[np.argpartition(val[ix], -12)[-12:]]
                if t == 0:
                    V = a[ix] @ b[ix]
                else:
                    # Only the first row is used for a projective pair.
                    V = M[ix] / np.maximum(vn[ix,None,None], 1e-30)
                v = self.o[ix].copy()
                v[:, :, 1:] = z[ix] @ V
                add(t, v, [(t,int(j),R) for j,R in zip(ix,V)])
            if score + gap < eps or gap <= 1e-10:
                break
        return score, None, it


def points(lo, hi):
    """Evaluate p1, p2, p3 and p4 at the relevant endpoints of this box.

    The LP uses four slots per direction. Repeat the pole four times
    and the two x2 endpoints twice each. The first index in product(x3,x2)
    only supplies this repetition. The direction p2 depends on x2 alone.
    """
    x2, x3, y3, x4, y4 = np.asarray((lo, hi), dtype=float).T
    return np.array([
        [[0,0,1]]*4,
        [[2*j/(1+j*j),0,(j*j-1)/(1+j*j)] for i,j in product(x3,x2)],
        [[2*a/(1+a*a+b*b), 2/(1+a*a+b*b)-1, 2*b/(1+a*a+b*b)] for a,b in product(x3,y3)],
        [[2*a/(1+a*a+b*b), 1-2/(1+a*a+b*b), 2*b/(1+a*a+b*b)] for a,b in product(x4,y4)]
    ])


def pack(model, sol, score):
    """Group rotations, mix in uniform output and round to the integer format.

    We keep only the free midpoint edges. The checker reconstructs all
    other edges by exact balance, then rechecks every norm and weight.
    """
    n = model.n
    nt = len(model.edges)
    blocks = {}
    b = np.zeros(n)
    p = np.zeros(n)
    edges = np.zeros((2, nt, 3))
    for a, (t, i, M) in sol:
        if i < 0:
            if t < 1:
                b[-1 - i] += a
            elif t == 1:
                p[-1 - i] += a
            continue
        if t < 2:
            (b if t == 0 else p)[:] += a * model.o[i, :, 0]
        if t > 0:
            edges[t - 1, i] += 0.5 * a * M[0]
        else:
            if i not in blocks:
                blocks[i] = [0.0, np.zeros((3, 3))]
            blocks[i][0] += a
            blocks[i][1] += a * M
    atoms = []
    scale = 10 ** 13

    # B and P use units of 1/(4*scale). Midpoint edges use 1/(8*scale).
    # The integer q in a frame block gives probability q/scale = 4q/S.
    # Reserve slack for integer rounding and the rational Gram bounds.
    rate = 1 - min(0.1 * score, 2e-05)

    def mat(X):
        return np.rint(X * scale * rate).astype('int64').tolist()
    for i, (a, M) in sorted(blocks.items()):
        if i < nt:
            k, labels = (0, model.edges[i])
        else:
            k, labels = model.desc[i - nt]
        q = int(np.ceil(a * (rate + 1e-11) * scale)) + 8
        if k == 1:
            V = M
        elif k == 5:
            V = 4 * atom(k)[0][:2] @ M
        elif k in (2, 3, 4, 7):
            z, _ = atom(k)
            V = np.array([M[0] * 2 * z[0, 0], M[1] * 4 * z[1, 1]])
        elif k == 0:
            V = M[:1]
        else:
            V = M[:1] * 2 * atom(k)[0][0, 0]
        atoms.append([k, list(labels), q, mat(V)])

    def masses(x):
        w = np.rint((x * rate + (1 - rate) / n) * 4 * scale).astype('int64').tolist()
        w[-1] += 4 * scale - sum(w)
        return w
    E = mat(4 * edges[0])
    F = mat(8 * edges[1][[j != n - 1 for i, j in model.edges]])
    return [masses(b), masses(p), atoms, E, F]

PARTITION = Path(__file__).with_name('partition.json')
DEFAULT_OUTPUT = Path(__file__).with_name('generated.json.gz')


@lru_cache(None)
def model(n):
    return LP(n, (1, 2, 3, 4, 6, 7, 112, 5))


def reconstruct_tree(tree):
    """Follow the supplied splits, find cap axes and collect boxes by cover index."""
    groups = defaultdict(list)

    def visit(node, lo, hi):
        if node is None:
            return None
        elif node == 'cap':
            h, signs = find_axis(lo, hi)
            verify.caps(h, signs, lo, hi)
            return [h, signs]
        elif type(node) is int:
            groups[node].append((lo, hi))
            return node
        else:
            k, left, right = node
            lower, upper = lo[:], hi[:]
            lower[k] = upper[k] = (lo[k] + hi[k])/2
            return [k, visit(left, lo, upper), visit(right, lower, hi)]

    tree = visit(tree, *verify.root())
    if set(groups) != set(range(len(groups))):
        raise ValueError('group numbers must start at 0 and be contiguous')
    return tree, groups


def solve_group(job):
    """Seek one common LP solution for all corners of every box in this group."""
    index, boxes = job
    corners = np.concatenate([points(*box) for box in boxes], axis=1)
    failure = 'no LP solution'
    # A degenerate LP can stall the primal simplex on some platforms.
    # Retry with dual simplex before declaring the group unresolved.
    for eps, rounds, strategy in [(3e-9, 60, 4), (5e-10, 100, 4), (5e-10, 100, 1)]:
        for n in (4, 3):
            lp = model(n)
            score, sol, _ = lp.solve(corners[:n], eps=eps, maxiter=rounds, strategy=strategy)
            if sol is None:
                continue
            item = pack(lp, sol, score)
            try:
                z = verify.rows(item)
                for box in boxes:
                    verify.support(z, *box)
            except ValueError as error:
                failure = str(error)
                continue
            return index, item, None
    return index, None, failure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=min(6, os.cpu_count() or 1))
    parser.add_argument('--output', type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be a positive integer')
    tree = json.loads(PARTITION.read_text(encoding='ascii'))
    tree, groups = reconstruct_tree(tree)
    start = time.monotonic()
    covers = [None]*len(groups)
    print(f'{sum(map(len, groups.values()))} boxes in {len(groups)} groups', flush=True)
    tasks = sorted(groups.items(), key=lambda item: -len(item[1]))
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for i, (idx, item, error) in enumerate(pool.map(solve_group, tasks, chunksize=3), 1):
            if error is not None:
                print('unresolved', idx, error, flush=True)
            covers[idx] = item
            if i % 250 == 0 or i == len(groups):
                print(f'{i}/{len(groups)} groups, {time.monotonic()-start:.1f} s', flush=True)
    if None in covers:
        raise RuntimeError('Incomplete search. No certificate written.')
    proof = {'tree': tree, 'covers': covers}
    verify.verify(proof)
    payload = json.dumps(proof, separators=(',', ':')).encode('ascii')
    args.output.write_bytes(gzip.compress(payload, mtime=0))
    print('Wrote', args.output)


if __name__ == '__main__':
    main()
