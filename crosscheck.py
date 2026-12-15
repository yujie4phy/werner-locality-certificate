"""Visibility-independent certificate verifier. Python 3.9+ standard library.

Run python3 crosscheck.py with tetrahedra.json.gz in the same directory.
No solver or floating arithmetic is used. The normalization and midpoint
correction are fixed, and contact tests use arc endpoints and box corners.

Use D(theta) for the probability that two conditionally independent signs
disagree at angular distance theta. For any integer m >= 2, D(pi/m) >= 1/m.
Take m equal steps along a great semicircle. Draw fresh signs at vertices
0,...,m-1 and set s_m = -s_0. Antipodality gives the correct conditional
law of s_m, independent of s_{m-1} given the hidden variable. The union
bound on the m changes of sign gives the claim. Also D(pi/2)=1/2.
For 0 <= theta <= 2*pi/3, three unit vectors with all mutual angles theta
exist since their Gram matrix is positive semidefinite. At most two pairs
of signs disagree in any triple, hence 3 D(theta) <= 2. These facts give
the visibility-independent weight bounds used below.
"""
import gzip
import json
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt
from pathlib import Path

PREC = 10**14
ERR = Q(1, PREC)
SHRINK = Q(1, 10**6)
GAIN = 1 - SHRINK
MARGIN = Q(1, 10**6)
HALF = Q(1, 2)
TILTS = {0,2,3,4,5,6,8,10,12,16,20,24,32,48,64,96,128,192,256,384,512}
CYCLIC = {3,4,5,6,8,10,12,16,20,24,32,48}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sqrt_bounds(lo, hi):
    """Enclose sqrt([lo,hi]) by rounding out on a finer integer grid."""
    require(0 <= lo <= hi, "invalid square root")
    grid = PREC**2
    return (Q(isqrt(lo.numerator * grid**2 // lo.denominator),grid),
            Q(1+isqrt(hi.numerator * grid**2 // hi.denominator),grid))


@lru_cache(None)
def cosine_bounds(n):
    """Enclose cos(pi/n) by repeated half angles. n=0 denotes infinity."""
    if n == 0:
        return Q(1),Q(1)
    if n == 2:
        return Q(0),Q(0)
    if n == 3:
        return HALF,HALF
    if n == 5:
        low,high = sqrt_bounds(5,5)
        return (1+low)/4,(1+high)/4
    require(n>2 and n%2==0, "unsupported angle")
    low,high = cosine_bounds(n//2)
    return sqrt_bounds((1+low)/2,(1+high)/2)


def rounded(bounds):
    """A rational approximant within 1/PREC of the entire given interval."""
    low,high = bounds
    q = Q(((low+high)*PREC+1)//2, PREC)
    require(q-ERR <= low <= high <= q+ERR, "insufficient precision")
    return q


@lru_cache(None)
def cyclic_pair(m):
    low,high = cosine_bounds(m)
    return rounded((low,high)), rounded(sqrt_bounds(1-high**2,1-low**2))


@lru_cache(None)
def tilt_pair(m):
    # c=cos(pi/(2m)), g=sqrt(1+sin^2(pi/(2m)))=sqrt(2-c^2).
    low,high = cosine_bounds(2*m)
    return rounded((low,high)), rounded(sqrt_bounds(2-high**2,2-low**2))


def unit(a):
    """Each coordinate is within 2/PREC of the exact normalized integer vector."""
    norm_sq = sum(x*x for x in a)
    require(norm_sq > 0, "zero axis")
    # Use a rational upper bound on the norm with error at most 1/PREC.
    # An integer direction has length at least 1. Division by the upper
    # bound and subsequent rounding down cost at most 1/PREC each.
    denominator = isqrt(norm_sq * PREC**2) + 1
    return [Q(x*PREC**2 // denominator, PREC) for x in a]


def cross(a,b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def perpendicular(a,b):
    return unit(cross(cross(a,b),a))


def combine(weights, dimension, scale, enhanced):
    """Mass bounds are exact. Each vector coordinate has error <= 4/PREC."""
    rows = [[Q(0)]*4 for i in range(dimension)]
    total = 0
    for q, code, labels, axes in weights:
        require(type(q) is int and q >= 0, "bad weight")
        require(type(code) is int and 0 <= code <= (6 if enhanced else 1), "bad kind")
        require(len(labels) == [1,2,3,4,3,2,3][code] == len(set(labels)), "bad outputs")
        require(all(type(i) is int and 0 <= i < dimension for i in labels), "output range")
        require(len(axes) == [0,1,3,3,3,2,3][code], "bad axis count")
        require(all(len(a)==3 and all(type(u) is int for u in a) for a in axes), "bad axis")
        total += q
        weight = Q(q,scale)

        def add(index, mass, *terms):
            row = rows[labels[index]]
            row[0] += weight*mass
            for factor, direction in terms:
                for k, a in enumerate(direction, 1):
                    row[k] += weight*factor*a

        if code == 0:
            add(0, 1)
        if code == 1:
            direction = unit(axes[0])
            add(0, HALF, (HALF,direction))
            add(1, HALF, (-HALF,direction))
        if code == 2:
            # The cyclic rows are (s_i-s_{i-1})/4. Consecutive gaps
            # pi-pi/m_i add to 2*pi. Antipodality and the semicircle
            # bound give E|F_i|=(1-D(pi/m_i))/2 <= (1-1/m_i)/2.
            z,x,ms = axes
            require(sorted(ms) in ([3,3,3],[2,4,4],[2,3,6]), "bad cyclic angles")
            root,side = unit(z),perpendicular(z,x)
            ds = [root]
            for m,sign in [(ms[1],1),(ms[0],-1)]:
                co,si = cyclic_pair(m)
                # Two products of unit coordinates give error <= 6/PREC.
                ds.append([-co*a+sign*si*b for a,b in zip(root,side)])
            for i in range(3):
                a,b = ds[i],ds[i-1]
                mass = HALF*(1-Q(1,ms[i]))
                add(i, mass, (Q(1,4),a), (-Q(1,4),b))
        if code == 3:
            root = unit(axes[0])
            for j in (0,1):
                side = perpendicular(axes[0],axes[j+1])
                trunk = (Q((-1)**j,4), root)
                for k in (0,1):
                    add(2*j+k, Q(1,4), trunk, (Q((-1)**k,4),side))
        if code in (4,5):
            # For d_+/- = c z +/- sin(delta) x, use Z=(s_++s_-)/4.
            # The m=0 convention means delta=0 and only uses D(0)>=0.
            m,u,v = axes[-1]
            require(m in TILTS and u==v==0, "bad tilt")
            c,g = tilt_pair(m)
            root = unit(axes[0])
            mass = HALF*(1-Q(1,m)) if m else HALF
            add(0, mass, (c/2,root))
            if code == 5:
                add(1, mass, (-c/2,root))
            else:
                # Use rows Z, (-s_++s_y)/4, (-s_--s_y)/4. Choose x,y
                # orthonormal in z-perp so that y-sin(delta)x = g*side.
                # The sign s_y is taken on an axis orthogonal to d_+/-,
                # so each of the last two rows has cost 1/4 exactly.
                # Products c*root and g*side have coordinate errors at
                # most 3/PREC and 5/PREC; dividing by four suffices.
                side = perpendicular(axes[0],axes[1])
                add(1, Q(1,4), (-c/4,root), (g/4,side))
                add(2, Q(1,4), (-c/4,root), (-g/4,side))
        if code == 6:
            # Cyclic decoder on c*z+s*x, -z, c*z-s*x, with alpha=pi/m.
            # Costs are D(2*alpha)/2 <= 1/3 and twice
            # (1-D(alpha))/2 <= (1-1/m)/2. Their upper bounds can sum
            # to more than one: centre() checks sufficiency after mixing.
            m,u,v = axes[-1]
            require(m in CYCLIC and u==v==0, "bad symmetric angles")
            c,s = cyclic_pair(m)
            root,side = unit(axes[0]),perpendicular(axes[0],axes[1])
            mass = HALF*(1-Q(1,m))
            # Each row's coordinate error is <= (5+3)/(4*PREC).
            add(0, Q(1,3), (s/2,side))
            add(1, mass, (-(1+c)/4,root), (-s/4,side))
            add(2, mass, ((1+c)/4,root), (-s/4,side))
    require(total == scale, "weights do not sum to one")
    return rows


def centre(node):
    scale = node['scale']
    require(type(scale) is int and scale>0, "bad scale")
    extras = node['extra']
    m = len(extras)
    require(m == 4, "expected four rows")
    require(all(type(e) is int and e>=0 for e in extras), "bad spare mass")
    a,b,c = [combine(node[key],m,scale,key=='B') for key in 'ABC']
    for row,e in zip(b,extras):
        row[0] += Q(e,scale)
    # Detect exact null outcomes directly in the stored components.
    indices = [i for i in range(4) if extras[i] or any(
        atom[0] > 0 and i in atom[2] for name in ('A','B','C') for atom in node[name])]
    for i in set(range(4)) - set(indices):
        require(all(not any(table[i]) for table in (a,b,c)), "invalid null row")
    for table in (b,c):
        spare = 1 - GAIN*sum(row[0] for row in table)
        require(spare >= 0, "mass exceeded")
        for i in indices:
            table[i] = [GAIN*u for u in table[i]]
            table[i][0] += spare/len(indices)
        require([sum(column) for column in zip(*table)] == [1,0,0,0], "sum")
    # Each reconstructed coordinate has error at most 4/PREC, hence
    # each residual coordinate has error at most 8/PREC.
    residual = [[(y+z)/2 - GAIN*x for x,y,z in zip(a[i],b[i],c[i])] for i in indices]
    costs = [sum(map(abs,row[1:])) + 24*ERR for row in residual[:-1]]
    costs.append(sum(costs))
    require(all(row[0]>=cost for row,cost in zip(residual,costs)), "binary repair")
    return [[(2*y+z)/3 for y,z in zip(*pair)] for pair in zip(b,c)], indices


@lru_cache(None)
def arc(x):
    return ((1-x*x)/(1+x*x), 2*x/(1+x*x))


def squared_range(l,h):
    return max(l,0,-h)**2, max(abs(l),abs(h))**2


def geometric(lo,hi):
    x,y = lo[:2]
    X,Y = hi[:2]
    if x>Y or y*y+2*x*y>1:
        return 'angles'
    h,u,v = lo[2:]
    H,U,V = hi[2:]
    r,R = squared_range(u,U)
    t,T = squared_range(v,V)
    if r+t>1:
        return 'disk'
    G,d = arc(h)
    g,D = arc(H)
    # The absolute apex projection increases with |v| on this domain.
    if min(arc(Y)[0]*g,2*max(0,v,-V)/(1+R+t))**2 >= Q(24,25):
        return 'cap'
    # Disprove at least one adjacent face distance inequality by bounding
    # its signed difference from below. For edge ij, [l,L] encloses
    # ||n_i+n_j||^2/4. [ax,bx] and [ay,by] enclose its coordinate sums.
    a = (arc(y)[1],arc(Y)[1],-arc(y)[0],-arc(Y)[0])
    b = (0,0,1,1)
    c = (-arc(X)[1],-arc(x)[1],-arc(x)[0],-arc(X)[0])
    for i,j,l,L in [
        (a,b,y*y/(1+y*y),Y*Y/(1+Y*Y)),
        (c,b,x*x/(1+x*x),X*X/(1+X*X)),
        (a,c,(1-X*Y)**2/(1+X*X)/(1+Y*Y),(1-x*y)**2/(1+x*x)/(1+y*y))]:
        ax,bx,ay,by = [f+j0 for f,j0 in zip(i,j)]
        dot = max(xx*uu+yy*vv for xx,uu,yy,vv in product((ax,bx),(u,U),(ay,by),(v,V)))
        f = d-1 + (1+d)*(r+t)
        # d*sqrt(1-d^2) increases on the whole altitude range.
        lower = (d*d*(1+d-(1-d)*min(1,R+T))
                 + min(l*g*g*f,L*G*G*f) - max(2*d*G*dot,2*D*g*dot))
        if lower>0:
            return 'face'
    raise ValueError("unjustified geometry leaf")


def support(rows,lo,hi,indices):
    # A positive linear projection along an arc of length less than pi is
    # bounded below by its two endpoint values. Check planar positivity
    # before applying this principle separately in the two angular variables.
    require(len(lo)==5 and len(rows)==4, "wrong dimensions")
    x,y = lo[:2]
    X,Y = hi[:2]
    heights = {lo[2],hi[2]}
    gaps = []
    for (mass,a,b,c),axis in zip(rows,[
            [(arc(z)[1],-arc(z)[0]) for z in {y,Y}],
            [(0,1)],
            [(-arc(z)[1],-arc(z)[0]) for z in {x,X}]]):
        for dx,dy in axis:
            planar = a*dx+b*dy
            require(planar > 8*ERR, "planar sign")
            for q in heights:
                radius,height = arc(q)
                gaps.append(radius*planar + height*c - mass)
    if 3 not in indices:
        require(all(entry == 0 for entry in rows[3]), "invalid apex equality")
    else:
        mass,a,b,c = rows[3]
        # On clearing the positive stereographic denominator, the test
        # is concave in the two coordinates. Four corners suffice.
        require(c+4*ERR <= mass, "apex sign")
        for u,v in product(*zip(lo[3:],hi[3:])):
            r2 = u*u+v*v
            gaps.append((2*u*a+2*v*b+(r2-1)*c)/(1+r2) - mass)
    lower = min(gaps) - 12*ERR
    require(lower >= MARGIN, "projection failed")
    return lower


def walk(node,lo,hi,tally):
    if isinstance(node,list):
        i,left,right = node
        require(type(i) is int and 0<=i<len(lo), "bad split")
        lower,upper = lo[:],hi[:]
        lower[i] = upper[i] = (lo[i]+hi[i])/2
        return min(walk(left,lo,upper,tally),walk(right,lower,hi,tally))
    if node=='p':
        tally[geometric(lo,hi)] += 1
        return Q(1)
    rows, indices = centre(node)
    tally["four active" if 3 in indices else "zero apex"] += 1
    return support(rows,lo,hi,indices)


def main():
    with gzip.open(Path(__file__).with_name("tetrahedra.json.gz"),"rt",encoding="ascii") as f:
        data = json.load(f)
    require(data.get("format") == "werner-tetrahedra-universal-v1", "unexpected schema")
    counts = Counter()
    lo = [Q(i) for i in (0,0,0,-1,-1)]
    hi = [Q(29,50),Q(1),Q(43,250),Q(1),Q(1)]
    gap = walk(data["tree"],lo,hi,counts)
    print("Tetrahedra,",sum(counts.values()),"boxes:",dict(counts))
    print("List boxes:",counts["four active"]+counts["zero apex"])
    print("Nonzero projection margin in units of 1e-9, rounded down:",gap*10**9//1)
    print("PASS. Fixed correction 1/1000000. All four rows verified per list.")


if __name__ == "__main__":
    main()
