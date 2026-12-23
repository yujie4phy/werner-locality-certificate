"""Verify the certificate for Lemma 4 (Appendix D) using Python 3.9+.

Run python3 verify.py [proof.json.gz]. The default reads the distributed
Base64 copy if the gzip file is absent. No solver or partition file is needed.
We check each decomposition once, then prove coverage on its assigned boxes.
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


# The rotations are rational, so the only irrational numbers in B are the
# cosines and sines of the directions phi_k in Table III. We store them in
# units of 1/D, with an error of less than 2 units.
D = 10**40
r2, r3, r6 = (isqrt(n*D*D) for n in (2, 3, 6))
cosine = {0: D, 60: D//2, 90: 0, 120: -D//2, 150: -r3//2, 165: -(r6+r2)//4,
          210: -r3//2, 225: -r2//2, 240: -D//2}
sine = {0: 0, 60: r3//2, 90: D, 120: r3//2, 150: D//2, 165: (r6-r2)//4,
        210: -D//2, 225: -r2//2, 240: -r3//2}
# Frames 1 to 6: directions phi_k in degrees, and weight bounds times 24.
planar = {1: ((0, 150), (10, 10)),
          2: ((0, 165), (11, 11)),
          3: ((0, 120, 240), (8, 8, 8)),
          4: ((0, 90, 225), (6, 9, 9)),
          5: ((0, 90, 210), (6, 8, 10)),
          6: ((0, 60, 210), (8, 10, 10))}
# For every frame: four times the reference Bloch vectors, in units of 1/D, and
# the weight bounds times 24. These vectors are d_k - d_{k+1} for frames 1 to 6.
# Frame 7 is the orthonormal frame with the decoding map of the main text.
frames = {7: ([[D, D, 0], [D, -D, 0], [-D, 0, D], [-D, 0, -D]], (6, 6, 6, 6))}
for f, (phi, bounds) in planar.items():
    d = [[cosine[t], sine[t], 0] for t in phi]
    frames[f] = ([add(u, neg(v)) for u, v in zip(d, d[1:]+d[:1])], bounds)
# At scale D, an approximated planar chord has Euclidean error < 4 sqrt(2).
# The exact orthogonal transformation preserves this bound. Flooring its
# three coordinates adds < sqrt(3). There are at most three planar outcomes
# per copy. Frame 7 has four exact reference vectors, so only flooring applies.
# Even if outcomes merge, sum(q) <= S gives error < 25S in each row of U.
# At scale 8DS, at most three reconstructed midpoint edges can affect a
# label, giving error < 75S in its cost before rounding norms upward.
# At scale 12DS the error in a Bloch vector of K is < 50S. The direction
# numerators have norm equal to their denominator, at most 3 on the root
# box. The cleared contact errors are < 150S and coefficient errors < 50S.
MARGIN = 1000


def rotation(q):
    """Return N and N times the rational rotation matrix of an integer quaternion.

    Here N is the squared norm of the quaternion. A fifth entry -1 multiplies
    the matrix by -1, which gives the improper orthogonal transformations.
    """
    check(len(q) == 4 or q[4:] == [-1], 'quaternion')
    a, b, c, d = q[:4]
    n = a*a+b*b+c*c+d*d
    check(n > 0, 'quaternion')
    M = [[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
         [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
         [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]]
    return n, [neg(r) for r in M] if len(q) == 5 else M


def norm(v):
    """Round the norm of an integer vector up."""
    square = dot(v, v)
    r = isqrt(square)
    return r + (r*r < square)


def rows(node):
    """Check B, P and P' = (B+P)/2. Return S and approximations to 12DS times the rows of K.

    Each block [f, labels, q, quaternion] of B rotates frame f, uses it with
    probability q/S and assigns its outcomes to the given labels. The weights
    b, p and the pair vectors E of P use units of 1/S. The pair vectors F of P'
    use units of 1/(2S). The Bloch vectors U of B use units of 1/(4DS).
    """
    b, p, blocks, E, F = node
    n, S = len(b), sum(b)
    check(n in (3, 4) and len(p) == n and S > 0 and sum(p) == S, 'normalization')
    uses = [0]*n
    U = [[0]*3 for _ in range(n)]
    budget = 0
    for f, labels, q, quaternion in blocks:
        Z, bounds = frames[f]
        N, M = rotation(quaternion)
        budget += q
        check(q >= 0 and len(labels) == len(Z) and all(0 <= j < n for j in labels), 'block')
        for i, r, z in zip(labels, bounds, Z):
            uses[i] += q*r
            U[i] = add(U[i], [q*(dot(row, z)//N) for row in M])
    # The unused probability and the extra outcome can supply the remaining
    # weights of B in every symmetric model if these bounds hold.
    check(budget <= S and all(uses[i] <= 24*b[i] for i in range(n)), 'B')

    # A pair (i, j) of P or P' contributes opposite Bloch vectors and the same
    # weight to both outcomes. For P', the pair (i, n-1) is fixed by the Bloch
    # vector of outcome i. Outcome n-1 then balances, since the Bloch vectors
    # of all outcomes sum to zero in every frame and in P. This identity
    # holds for the exact vectors. The floored U need not sum to zero.
    pairs = list(combinations(range(n), 2))
    check(len(E) == len(pairs) and len(F) == len(pairs)-n+1, 'pairs')
    V = [[0]*3 for _ in range(n)]
    cost = [0]*n
    for (i, j), v in zip(pairs, E):
        check(len(v) == 3, 'dimension')
        V[i], V[j] = add(V[i], v), add(V[j], neg(v))
        cost[i] += norm(v)
        cost[j] += norm(v)
    check(all(c <= w for c, w in zip(cost, p)), 'P')
    rest = [add(u, [4*D*x for x in v]) for u, v in zip(U, V)]  # twice P'
    cost = [0]*n
    free = iter(F)
    for i, j in pairs:
        if j < n-1:
            v = [4*D*x for x in next(free)]
            rest[i], rest[j] = add(rest[i], neg(v)), add(rest[j], v)
        else:
            v = rest[i]
        check(len(v) == 3, 'dimension')
        cost[i] += norm(v)
        cost[j] += norm(v)
    check(all(c + MARGIN*S <= 4*D*(x+y) for c, x, y in zip(cost, b, p)), 'midpoint')
    return S, [[4*D*(2*b[i]+p[i]), *add(add(U[i], U[i]), [4*D*x for x in V[i]])] for i in range(n)]


def root():
    """Initial box in tree order (x2, x3, y3, x4, y4), with split indices 0 to 4."""
    return [Q(0), Q(-1), Q(-1), Q(-1), Q(-1)], [Q(3, 4), Q(1), Q(1), Q(1), Q(1)]


def sq(lo, hi):
    """Return the exact range of x^2 on [lo, hi]."""
    return max(0, lo, -hi)**2, max(abs(lo), abs(hi))**2


def geometric(lo, hi):
    """Prove that a type (i) leaf contains no admissible tetrahedron.

    The suffix _hi denotes the upper endpoint of a coordinate interval.
    Any failed exclusion is inconclusive, so an unclassified leaf is rejected.
    """
    x2, x3, y3, x4, y4 = lo
    x2_hi, x3_hi, y3_hi, x4_hi, y4_hi = hi
    # The labels satisfy p1.p2 <= p2.p3 <= p1.p3 and p1.p2 <= -1/3.
    # In these coordinates p2.p3 <= p1.p3 requires y3 >= x2*x3.
    if 2*x2*x2 > 1 or y3_hi < min(x2*x3, x2_hi*x3):
        return 'order'
    x3_sq_min, x3_sq_max = sq(x3, x3_hi)
    y3_sq_min, y3_sq_max = sq(y3, y3_hi)
    x4_sq_min, x4_sq_max = sq(x4, x4_hi)
    y4_sq_min, y4_sq_max = sq(y4, y4_hi)
    r3_min, r3_max = x3_sq_min+y3_sq_min, min(1, x3_sq_max+y3_sq_max)
    r4_min, r4_max = x4_sq_min+y4_sq_min, min(1, x4_sq_max+y4_sq_max)
    # r3 and r4 here are squared radii. The Y component of the balance
    # equation and w3 >= w4 require x3^2 + y3^2 >= x4^2 + y4^2.
    if r3_min >= 1 or r4_min >= 1 or r4_min > r3_max:
        return 'disk'
    # For x3 < 0 the numerator of p2.p3 - p1.p2 decreases in x2 and y3
    # and is convex in x3. The unit disk gives a second upper bound.
    if x3_hi < 0:
        if max(4*x2*j + (1-x2*x2)*((1-y3)**2+j*j) for j in (x3, x3_hi)) < 0:
            return 'order'
        if 4*x2*x3_hi + (1-x2*x2)*(1+r3_max-2*y3) < 0:
            return 'order'
    # p2.p3 must be strictly negative.
    if 2*min(x2*x3, x2_hi*x3) >= max((1-x2*x2)*y3_hi, (1-x2_hi*x2_hi)*y3_hi):
        return 'order'
    # The X components cannot all be nonnegative since p2 has positive X.
    if x3 >= 0 and x4 >= 0:
        return 'weights'
    # Bound the ratio (1-x3^2-y3^2)/(1-x4^2-y4^2) in (0,1].
    low = (Q(1)-r3_max)/(1-r4_min)
    high = min(1, (1-r3_min)/(1-r4_max)) if r4_max < 1 else 1
    # d and e bound the coefficients of d + ratio*e <= 0 from below.
    # The first row comes from w2 >= w4, the second from w1 >= w4.
    # In the first e the quadratic in x2 is concave if x4 < 0, increasing otherwise.
    constraints = [
        (min((1+x2*x2)*x3, (1+x2_hi*x2_hi)*x3),
         min((1+x2*x2)*x4 + x2*(1+r4_min), (1+x2_hi*x2_hi)*x4 + x2_hi*(1+r4_min))),
        (min((1-x2*x2)*x3, (1-x2_hi*x2_hi)*x3) + min(2*x2*y3, 2*x2_hi*y3),
         min((1-x2*x2)*x4, (1-x2_hi*x2_hi)*x4) + x2*(x4_sq_min+(1+y4)**2))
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

    x2, x3, y3, x4, y4 = zip(lo, hi)
    test(0, (0, 0, 1))
    for u in x2:
        test(1, (2*u/(1+u*u), 0, (u*u-1)/(1+u*u)))
    for i, orientation, xs, ys in ((2, 1, x3, y3), (3, -1, x4, y4)):
        for a, b in product(xs, ys):
            r = a*a+b*b
            test(i, (2*a/(1+r), orientation*(1-r)/(1+r), 2*b/(1+r)))


def support(cover, lo, hi):
    """Prove p_i.z_i >= mu_i for the same K throughout a type (iii) box.

    Each row depends only on its own direction. After clearing positive
    denominators, check concavity before using the endpoints or corners.
    A three-row K has an implicit zero fourth effect.
    """
    S, rows = cover
    margin = MARGIN*S
    x2, x3, y3, x4, y4 = lo
    x2_hi, x3_hi, y3_hi, x4_hi, y4_hi = hi
    m, a, b, c = rows[0]
    check(c >= m + margin, 'pole')
    m, a, b, c = rows[1]
    check(c + margin <= m, 'concavity at second vertex')
    check(min(2*a*r + c*(r*r-1) - m*(1+r*r) for r in (x2, x2_hi)) >= margin, 'second vertex')
    for row, sign, xs, ys in zip(rows[2:], (1, -1),
                                 ((x3, x3_hi), (x4, x4_hi)),
                                 ((y3, y3_hi), (y4, y4_hi))):
        m, a, b, c = row
        b *= sign
        check(b + m >= margin, 'disk concavity')
        for i, j in product(xs, ys):
            check(2*a*i + 2*c*j + b - m >= (m+b)*(i*i+j*j) + margin, 'disk corner')


def inspect_types(node):
    if type(node) is list:
        for item in node:
            inspect_types(item)
    else:
        check(type(node) is int, 'integer')


def verify(data):
    """Check all decompositions and visit both halves of every bisection."""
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
            support(covers[tree], lo, hi)
            counts[len(covers[tree][1])] += 1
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
    labels = Counter(len(cover[1]) for cover in covers)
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
              '6ff63b2432c434dc73c4f56a78f250c258c4c4242d212b1d3c571da0e14c373a',
              'distributed certificate checksum')
        verify(json.loads(gzip.decompress(payload)))
    else:
        with gzip.open(path, 'rt') as f:
            verify(json.load(f))
