"""Certify the three branch tables and return their common centre.

The tetrahedral certificate stores exact integers only.
verify(cert) returns rows [mass,x,y,z], each entry within 2/SCALE after
division by SCALE. No LP tolerances or correctness assumptions are needed.
Mixing with uniform noise repairs the LP equality and normalization defects.
No visibility parameter is used. Conditional independence, isotropy and
antipodality give D(pi/n) >= 1/n by an n-step semicircle, D(pi/2) = 1/2
and D(t) <= 2/3 for 0 <= t <= 2*pi/3 by sampling three equiangular axes.
Here D denotes the disagreement probability for two signs.
"""
from math import isqrt
from functools import lru_cache

SCALE = 10**13
P = SCALE
H = 1000*P
U = 4*H*P  # Denominator for entries of a raw weighted table.
ERROR = 2


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


R = H*H   # Extra precision before truncating the spatial terms.
TILTS = {0,2,3,4,5,6,8,10,12,16,20,24,32,48,64,96,128,192,256,384,512}
SYMMETRIC = {3,4,5,6,8,10,12,16,20,24,32,48}


def axis(d):
    """Each integer coordinate is within 1 of R*d_i/|d|."""
    s = dot(d,d)
    if not s:
        raise ValueError("zero direction")
    return [(1 if x>=0 else -1)*isqrt((x*R)**2//s) for x in d]


def orthogonal(a,b):
    """Project b into the normal plane of a using exact integer arithmetic."""
    s,t = dot(a,a),dot(a,b)
    return axis([s*y-t*x for x,y in zip(a,b)])


@lru_cache(None)
def cosine(n):
    """Integer lower and upper bounds on R*cos(pi/n), with 0 for infinity."""
    if n == 0:
        return R,R
    if n == 2:
        return 0,0
    if n == 3:
        return R//2,R//2
    if n == 5:
        lo = (R+isqrt(5*R*R))//4
        return lo,lo+1
    if n < 2 or n%2:
        raise ValueError("unsupported cosine")
    a,b = cosine(n//2)
    return isqrt((R+a)*R//2),isqrt((R+b)*R//2)+1


@lru_cache(None)
def trig(n,tilt=False):
    """Within 100000 units at scale R, return cosine and a square root.

    The angle is pi/n. The second value is sin(pi/n), except in a tilt
    where it is sqrt(1+sin(pi/n)^2). All interval widths are checked.
    """
    lo,hi=cosine(n)
    t=(2 if tilt else 1)*R*R
    a,b=isqrt(t-hi*hi),isqrt(t-lo*lo)+1
    if not (0<=lo<=hi<=R and hi-lo<=100000 and b-a<=100000):
        raise ValueError("trigonometric enclosure too wide")
    return lo,a


def scaled(v):
    """Input at scale R squared, truncate to scale H.

    Every expression passed here is a sum of at most two products of a
    trig scalar (absolute value <= 2, error <= 100000/R) and a unit axis
    coordinate (error <= 1/R). Thus pre-truncation error is < 300000/R,
    and truncation adds < 1/H. Each output error is < 2 in H units.
    """
    return v*H//(R*R)


def upper(n):
    """Round (1-1/n)/2 upwards in units of 1/(4H)."""
    return 2*H-(2*H//n if n else 0)


def mixture(parts,m,sign):
    """Mass bounds rounded upwards, spatial error at most 4*P units of 1/U."""
    rows = [[0]*4 for _ in range(m)]
    total = 0
    for w,kind,labels,axes in parts:
        if (type(w) != int or w < 0 or type(kind) != int or
                kind not in ((0,1,2,3,4,5,6) if sign else (0,1)) or
                len(labels) != (1,2,3,4,3,2,3)[kind] or len(set(labels)) != len(labels) or
                not all(type(i)==int and 0 <= i < m for i in labels) or
                len(axes) != (0,1,3,3,3,2,3)[kind] or
                not all(len(a)==3 and all(type(x)==int for x in a) for a in axes)):
            raise ValueError("malformed atom")
        total += w
        if kind == 0:
            rows[labels[0]][0] += 4*H*w
            continue
        if kind == 1:
            i,j = labels
            rows[i][0] += 2*H*w
            rows[j][0] += 2*H*w
            for k,x in enumerate(axis(axes[0]),1):
                rows[i][k] += 2*w*scaled(R*x)
                rows[j][k] -= 2*w*scaled(R*x)
        elif kind == 2:
            # The three cyclic gaps pi-pi/n_i sum to a full turn.
            z,x,ns=axes
            if sorted(ns) not in ([3,3,3],[2,4,4],[2,3,6]):
                raise ValueError("invalid cyclic signature")
            a,b=axis(z),orthogonal(z,x)
            directions=[[scaled(R*f) for f in a]]
            for n,sgn in ((ns[1],1),(ns[0],-1)):
                c,s=trig(n)
                directions.append([scaled(-c*f+sgn*s*g) for f,g in zip(a,b)])
            for i,n,v,u in zip(labels,ns,directions,directions[-1:]+directions[:-1]):
                rows[i][0] += w*upper(n)
                for k in range(3):
                    rows[i][k+1] += w*(v[k]-u[k])
        elif kind == 3:
            # The first axis is orthogonal to both secondary axes by construction.
            # Rotational symmetry hence gives E|F_i|=1/4 for each row.
            u,v,z = axes
            a,b,c = axis(u),orthogonal(u,v),orthogonal(u,z)
            for i,k1,k2,d in zip(labels,(1,1,-1,-1),(1,-1,1,-1),(b,b,c,c)):
                rows[i][0] += w*H
                for k in range(3):
                    rows[i][k+1] += w*scaled(R*(k1*a[k]+k2*d[k]))
        elif kind in (4,5):
            n,pad1,pad2=axes[-1]
            if n not in TILTS or pad1 or pad2:
                raise ValueError("invalid tilt")
            c,g=trig(2*n,True)
            cz=[scaled(c*f) for f in axis(axes[0])]
            i,j=labels[:2]
            rows[i][0] += w*upper(n)
            for k in range(3):
                rows[i][k+1] += 2*w*cz[k]
            if kind == 5:
                rows[j][0] += w*upper(n)
                for k in range(3):
                    rows[j][k+1] -= 2*w*cz[k]
            else:
                # The other two cyclic pairs are orthogonal. Their opposite
                # transverse components have length sqrt(1+sin(delta)^2)/4.
                gx=[scaled(g*f) for f in orthogonal(axes[0],axes[1])]
                for h,sgn in zip(labels[1:],(1,-1)):
                    rows[h][0] += w*H
                    for k in range(3):
                        rows[h][k+1] += w*(-cz[k]+sgn*gx[k])
        elif kind == 6:
            # The symmetric cyclic triple has gaps 2*pi/n and two copies
            # of pi-pi/n. Only the first uses the equiangular-triple bound.
            z,x,(n,pad1,pad2)=axes
            if n not in SYMMETRIC or pad1 or pad2:
                raise ValueError("invalid symmetric cycle")
            c,s=trig(n)
            a,b=axis(z),orthogonal(z,x)
            i,j,h=labels
            rows[i][0] += w*((4*H+2)//3)
            rows[j][0] += w*upper(n)
            rows[h][0] += w*upper(n)
            for k in range(3):
                sx=scaled(s*b[k])
                cz=scaled((R+c)*a[k])
                rows[i][k+1] += 2*w*sx
                rows[j][k+1] -= w*(cz+sx)
                rows[h][k+1] += w*(cz-sx)
    if total != P:
        raise ValueError("weights must sum to one")
    return rows


def verify(cert, *, diagnostics=False):
    """Return centre rows in SCALE units. With diagnostics also return the shrink loss as a fraction pair."""
    if cert.get("scale") != P or type(cert["scale"]) is not int:
        raise ValueError("wrong scale")
    extra = cert["extra"]
    m = len(extra)
    if m != 4 or any(type(x)!=int or x < 0 for x in extra):
        raise ValueError("invalid extra masses")
    A,B,C = [mixture(cert[k],m,k=="B") for k in "ABC"]
    for b,x in zip(B,extra):
        b[0] += 4*H*x
    W = sum(b[0] for b in B)

    # Distribute all correction mass over labels used by the input lists.
    # A label absent from every component with zero extra weight is exactly
    # zero in the corrected lists. No numerical inference of sparsity is used.
    active = sorted({i for key in "ABC" for w,_,labels,_ in cert[key]
                     if w for i in labels} | {i for i,e in enumerate(extra) if e})
    d = len(active)
    last = active[-1]
    # In units of 1/U each spatial entry has error <= 4P. The
    # residual B+C-2A has componentwise error <= 16P, hence 48P
    # covers the entire l1 norm. Exact vectors sum to zero.
    costs = {i: sum(abs(B[i][k] + C[i][k] - 2*A[i][k]) for k in (1,2,3))
             + 48*P for i in active[:-1]}
    costs[last] = sum(costs.values())
    N = max(U, W)
    for i in active:
        # Enforce the exact residual mass inequality on the active labels.
        N = max(N, (d*(costs[i]+2*A[i][0]-B[i][0]-C[i][0])+U+W+1)//2)
    # Scaling by U/N cannot magnify spatial errors. The centre
    # (2B+C)/3 has error <= 4P/U = 1/H before truncation to 1/P,
    # so each returned coefficient is accurate to 2/P.
    rows = [None]*4
    for i in range(4):
        if i not in active:
            if any(any(L[i]) for L in (A,B,C)):
                raise ValueError("inconsistent zero row")
            rows[i] = [0,0,0,0]
            continue
        b,c = B[i],C[i]
        mass = ((d*(2*b[0]+c[0])+3*N-2*W-U)*P)//(3*d*N)
        rows[i] = [mass]+[((2*b[k]+c[k])*P)//(3*N) for k in (1,2,3)]
    if diagnostics:
        return rows,(N-U,N)
    return rows
