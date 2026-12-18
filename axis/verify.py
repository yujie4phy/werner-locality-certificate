"""Exact coverage verifier for the seven cycles. Python 3.9+ standard library.
Run python3 verify.py [proof.json.gz]. See README.md for the encoding.
"""
from base64 import b64decode
from collections import Counter
from hashlib import sha256
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import gzip
import json
import sys


def check(ok, name):
    if not ok:
        raise ValueError(name)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def add(a, b):
    return [x+y for x, y in zip(a, b)]


def neg(a):
    return [-x for x in a]


# Each entry gives the diagonal of a lower Gram bound times R, followed
# by the edge-weight bounds times 24. Only type 5 has a cross term.
R = 10**13
check((29142135623730 - 3*R//2)**2 <= 2*R**2, 'sqrt(2)')
check(17320508075688**2 <= 3*R**2 <= 17320508075690**2, 'sqrt(3)')
check(4*9330127018922 <= 2*R + 17320508075688, 'cos^2(pi/12)')
check(34820508075688 <= 7*R//4 + 17320508075688, '7/4 + sqrt(3)')
cp = isqrt((R + 8660254037844)*R//2)  # lower bound for R cos(pi/12)
check(2*9829629131444 <= R + cp, 'cos^2(pi/24)')
shapes = {
    0:   ([R],                     [12, 12]),      # two mergers of type 1
    1:   ([R, R, R],               [6, 6, 6, 6]),  # orthonormal frame
    2:   ([7500000000000, 22500000000000],   [8, 8, 8]),     # 120, 120, 120
    3:   ([5000000000000, 29142135623730],   [6, 9, 9]),     #  90, 135, 135
    4:   ([R, R],                  [12, 6, 6]),    # one merger of type 1
    5:   ([19999999999998, 29999999999998],  [6, 8, 10]),    #  90, 120, 150
    6:   ([9330127018922],              [10, 10]),      # 150, 150
    7:   ([2500000000000, 34820508075688],   [8, 10, 10]),   #  60, 150, 150
    112: ([9829629131444],              [11, 11])       # 165, 165
}


def atom(k, q, M):
    """Test q^2 G - M M^T >= 0 on the independent rows of this cycle."""
    g, weights = shapes[k]
    d = len(g)
    check(len(M) == d and q >= 0 and all(len(x) == 3 for x in M), 'block')
    H = [[(q*q*g[i] if i == j else 0) - R*dot(x, y)
          for j, y in enumerate(M)] for i, x in enumerate(M)]
    if k == 5:
        # True off-diagonal is (sqrt(3)-3)/2. Its error is at most
        # 1/R, while each diagonal was decreased by 2/R.
        H[0][1] -= 6339745962156*q*q
        H[1][0] = H[0][1]
    check(all(H[i][i] >= 0 for i in range(d)), 'length')
    for i, j in combinations(range(d), 2):
        check(H[i][i]*H[j][j] >= H[i][j]**2, 'two-row minor')
    if d == 3:
        (x, a, b), (_, y, c), (_, _, z) = H
        check(x*y*z + 2*a*b*c >= x*c*c + y*b*b + z*a*a, 'determinant')

    # Restore the dependent rows. Each row of Z is in units of 1/S.
    u = M[0]
    if d == 3:
        v, w = M[1:]
        Z = [add(u, v), add(u, neg(v)), add(neg(u), w), neg(add(u, w))]
    elif k == 5:
        v = M[1]
        Z = [u, v, neg(add(u, v))]
    elif d == 2:
        v = M[1]
        Z = [add(u, u), add(neg(u), v), neg(add(u, v))]
    else:
        Z = [add(u, u), neg(add(u, u))]
    return weights, Z


def flows(n, vectors, goals=None):
    """Return the vector sum and an upper bound on the cost at each label."""
    out = [[0]*3 for _ in range(n)]
    cost = [0]*n
    it = iter(vectors)
    for i, j in combinations(range(n), 2):
        # For the midpoint, determine the last incident edge exactly.
        if goals is not None and j == n-1:
            v = add(goals[i], neg(out[i]))
        else:
            v = next(it)
        check(len(v) == 3, 'edge dimension')
        out[i] = add(out[i], v)
        out[j] = add(out[j], neg(v))
        square = dot(v, v)
        length = isqrt(square)
        if length*length < square:
            length += 1
        cost[i] += length
        cost[j] += length
    check(next(it, None) is None and (goals is None or out == goals), 'edges')
    return out, cost


def rows(node):
    """Check B, P and (B+P)/2. Return 3S times the rows of X."""
    b, p, atoms, E, F = node
    n, S = len(b), sum(b)
    check(n in (3, 4) and len(p) == n and S > 0 and sum(p) == S, 'normalization')
    uses = [0]*n
    U = [[0]*3 for _ in range(n)]
    budget = 0
    for k, labels, q, M in atoms:
        weights, Z = atom(k, q, M)
        budget += q
        check(len(labels) == len(weights) and all(0 <= j < n for j in labels), 'labels')
        for i, r, z in zip(labels, weights, Z):
            uses[i] += q*r
            U[i] = add(U[i], z)
    # Probability 4q/S for a block, times the upper weight r/24.
    check(4*budget <= S and all(uses[i] <= 6*b[i] for i in range(n)), 'B')
    V, cost = flows(n, E)
    check(all(c <= p[i] for i, c in enumerate(cost)), 'P')
    _, cost = flows(n, F, [add(u, v) for u, v in zip(U, V)])
    check(all(c <= p[i]+b[i] for i, c in enumerate(cost)), 'midpoint')
    return [[2*b[i]+p[i], *add(add(U[i], U[i]), V[i])] for i in range(n)]



def root():
    return [Q(0), Q(-1), Q(-1), Q(-1), Q(-1)], [Q(3, 4), Q(1), Q(1), Q(1), Q(1)]


def sq(lo, hi):
    """Return the exact range of x^2 on [lo, hi]."""
    return max(0, lo, -hi)**2, max(abs(lo), abs(hi))**2


def geometric(lo, hi):
    """Prove that a type (i) leaf contains no admissible tetrahedron.

    Lower endpoints are q,x,y,s,t. Upper endpoints are h,X,Y,S,T.
    Any failed exclusion is inconclusive, so an unclassified leaf is rejected.
    """
    q, x, y, s, t = lo
    h, X, Y, S, T = hi
    # The first three pairwise products are ordered, with the least <= -1/3.
    if 2*q*q > 1 or Y < min(q*x, h*x):
        return 'order'
    xx, XX = sq(x, X)
    yy, YY = sq(y, Y)
    ss, SS = sq(s, S)
    tt, TT = sq(t, T)
    v, V = xx+yy, min(1, XX+YY)
    w, W = ss+tt, min(1, SS+TT)
    # Both disk radii squared are < 1, and w3 >= w4 requires v >= w.
    if v >= 1 or w >= 1 or w > V:
        return 'disk'
    # p2.p3 >= p1.p2. For negative x the expression decreases in q
    # and is convex in x. The unit disk gives an additional upper bound.
    if X < 0:
        if max(4*q*j + (1-q*q)*((1-y)**2+j*j) for j in (x, X)) < 0:
            return 'order'
        if 4*q*X + (1-q*q)*(1+V-2*y) < 0:
            return 'order'
    # p2.p3 must be strictly negative.
    if 2*min(q*x, h*x) >= max((1-q*q)*Y, (1-h*h)*Y):
        return 'order'
    # The x components cannot all be nonnegative since p2 has positive x.
    if x >= 0 and s >= 0:
        return 'weights'
    # R=(1-x^2-y^2)/(1-s^2-t^2) belongs to (0,1].
    low = (1-V)/(1-w)
    high = min(1, (1-v)/(1-W)) if W < 1 else 1
    # d,e are lower bounds on the coefficients of d + R e <= 0.
    # The first row comes from w2 >= w4, the second from w1 >= w4.
    # In the first e the quadratic is concave if s<0, increasing otherwise.
    constraints = [
        (min((1+q*q)*x, (1+h*h)*x),
         min((1+q*q)*s + q*(1+w), (1+h*h)*s + h*(1+w))),
        (min((1-q*q)*x, (1-h*h)*x) + min(2*q*y, 2*h*y),
         min((1-q*q)*s, (1-h*h)*s) + q*(ss+(1+t)**2))
    ]
    for d, e in constraints:
        if e > 0:
            high = min(high, -d/e)
        elif e < 0:
            low = max(low, -d/e)
        elif d > 0:
            return 'weights'
    if low > high or high <= 0:
        return 'weights'
    raise ValueError('unjustified exclusion')


def caps(axis, signs, lo, hi):
    """Check a single signed axis on this entire type (ii) box, exactly."""
    check(type(axis) is list and len(axis) == 3 and
          all(type(a) is int for a in axis), 'integer cap axis')
    check(type(signs) is list and len(signs) == 4 and
          all(type(e) is int and e in (-1, 1) for e in signs), 'cap signs')
    norm2 = dot(axis, axis)
    check(norm2 > 0, 'zero axis')

    # Use h = axis and g = h/||h||. The unnormalized threshold is
    # sqrt(24/25) ||h||. Check signs before taking squares.
    def test(i, p):
        signed = signs[i] * dot(axis, p)
        check(signed >= 0 and 25*signed*signed >= 24*norm2, 'cap projection')

    # Each quadratic coefficient, after scaling by ||h||, is a signed
    # component of h minus the unnormalized threshold.
    for a in (signs[1]*axis[2], -signs[2]*axis[1], signs[3]*axis[1]):
        check(a <= 0 or 25*a*a <= 24*norm2, 'cap concavity')

    q, x, y, s, t = zip(lo, hi)
    test(0, (0, 0, 1))
    for u in q:
        test(1, (2*u/(1+u*u), 0, (u*u-1)/(1+u*u)))
    for i, orientation, xs, ys in ((2, 1, x, y), (3, -1, s, t)):
        for a, b in product(xs, ys):
            r = a*a+b*b
            test(i, (2*a/(1+r), orientation*(1-r)/(1+r), 2*b/(1+r)))


def support(rows, lo, hi):
    """Check one point, two endpoints and two sets of four corners."""
    q, x, y, s, t = lo
    h, X, Y, S, T = hi
    m, a, b, c = rows[0]
    check(c >= m, 'pole')
    m, a, b, c = rows[1]
    check(c <= m, 'concavity at second vertex')
    check(min(2*a*r + c*(r*r-1) - m*(1+r*r) for r in (q, h)) >= 0, 'second vertex')
    for row, sign, xs, ys in zip(rows[2:], (1, -1), ((x, X), (s, S)), ((y, Y), (t, T))):
        m, a, b, c = row
        b *= sign
        check(b + m >= 0, 'disk concavity')
        for i, j in product(xs, ys):
            check(2*a*i + 2*c*j + b - m >= (m+b)*(i*i+j*j), 'disk corner')


def inspect_types(node):
    if type(node) is list:
        for item in node:
            inspect_types(item)
    else:
        check(type(node) is int, 'integer')


def verify(data):
    covers = []
    for item in data['covers']:
        inspect_types(item)
        covers.append(rows(item))
    counts = Counter()
    used = set()

    def visit(tree, lo, hi):
        if tree is None:
            counts[geometric(lo, hi)] += 1
        elif type(tree) is list and len(tree) == 2:
            caps(tree[0], tree[1], lo, hi)
            counts['cap'] += 1
        elif type(tree) is int:
            check(0 <= tree < len(covers), 'cover index')
            used.add(tree)
            Z = covers[tree]
            support(Z, lo, hi)
            counts[len(Z)] += 1
        else:
            check(type(tree) is list and len(tree) == 3, 'tree')
            k, left, right = tree
            check(type(k) is int and 0 <= k < 5, 'bisection')
            l, h = lo[:], hi[:]
            l[k] = h[k] = (lo[k]+hi[k])/2
            visit(left, lo, h)
            visit(right, l, hi)

    visit(data['tree'], *root())
    check(len(used) == len(covers), 'unused covers')
    excluded = tuple(counts[k] for k in ('order', 'disk', 'weights'))
    labels = Counter(map(len, covers))
    print('Verified', sum(counts.values()), 'leaves')
    print('Excluded:', sum(excluded), '(order, disk, weights)', excluded)
    print('Caps:', counts['cap'])
    print('Covered:', counts[3]+counts[4], '(3 and 4 labels)', (counts[3], counts[4]))
    print('Stored covers:', len(used), '(3 and 4 labels)', (labels[3], labels[4]))
    return counts


if __name__ == '__main__':
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('proof.json.gz')
    if len(sys.argv) == 1 and not path.exists():
        # The GitHub copy stores the gzip file as Base64 for text transport.
        encoded = path.with_suffix('.gz.b64').read_bytes()
        payload = b64decode(b''.join(encoded.split()), validate=True)
        check(sha256(payload).hexdigest() ==
              '55cda1b2ba50bd13882c91d6b78d6fb688e23b2a0504c7d86774b5a01a884976',
              'distributed certificate checksum')
        verify(json.loads(gzip.decompress(payload)))
    else:
        with gzip.open(path, 'rt') as f:
            verify(json.load(f))
