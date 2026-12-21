"""Reconstruct an integer cap axis for each type-(ii) box using exact arithmetic."""
from fractions import Fraction
from itertools import combinations, product
from math import gcd, lcm


def _corners(lo, hi):
    """Return four signs and the 11 signed directions as rational vectors.

    The pole is fixed. The two endpoints of x2 give p2. The corners of
    (x3, y3) and (x4, y4) give four directions each for p3 and p4.
    """
    x2, x3, y3, x4, y4 = zip(map(Fraction, lo), map(Fraction, hi))

    def sign(interval):
        if interval[0] > 0:
            return 1
        if interval[1] < 0:
            return -1
        raise ValueError('A cap box cannot contain a direction on the equator')

    # Orient each direction toward the pole. The Z components of p3
    # and p4 have the signs of y3 and y4, respectively.
    signs = [1, -1, sign(y3), sign(y4)]
    points = [((0, 0, 1), 1)]
    for a in x2:
        i, d = a.numerator, a.denominator
        points.append(((-2*i*d, 0, d*d-i*i), d*d+i*i))
    for xs, ys, side, e in [(x3, y3, 1, signs[2]), (x4, y4, -1, signs[3])]:
        for a, b in product(xs, ys):
            d = lcm(a.denominator, b.denominator)
            i, j = int(a*d), int(b*d)
            r = i*i + j*j
            points.append(((2*e*i*d, e*side*(d*d-r), 2*e*j*d), d*d+r))
    return signs, points


def _candidates(points):
    """Try the pole, pair bisectors, then normals to planes through triples."""
    yield (0, 0, 1)
    for (a, d), (b, e) in combinations(points, 2):
        yield tuple(x*e + y*d for x, y in zip(a, b))
    for (a, d), (b, e), (c, f) in combinations(points, 3):
        u = [y*d - x*e for x, y in zip(a, b)]
        v = [z*d - x*f for x, z in zip(a, c)]
        yield (u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0])


def find_axis(lo, hi):
    """Return [primitive integer axis, four signs] for a type-(ii) box.

    Orient the axis toward the north pole. Since its z component after
    normalization is at least sqrt(24/25), each signed corner must have
    positive z component. The signed projections must be positive before
    squaring. The independent verifier also checks concavity.
    """
    signs, points = _corners(lo, hi)
    for x, y, z in _candidates(points):
        if z == 0:
            continue
        if z < 0:
            x, y, z = -x, -y, -z
        threshold = 24*(x*x + y*y + z*z)
        for (a, b, c), d in points:
            dot = a*x + b*y + c*z
            if dot <= 0 or 25*dot*dot < threshold*d*d:
                break
        else:
            k = gcd(x, y, z)
            return [[x//k, y//k, z//k], signs]
    raise ValueError('No cap axis found for this box')
