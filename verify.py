"""Visibility-independent exact cover verification for two-qubit Werner states. Run python3 verify.py.

The file tetrahedra.json.gz contains one five-dimensional tree. Each internal node [i,L,R]
bisects coordinate i at its midpoint, without excluding the boundary.
A leaf is either 'p' (checked geometrically) or an integer witness verified
by verify_lp. All inequalities are checked with integers or fractions.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import gzip
import json
from pathlib import Path
from verify_lp import verify, SCALE, ERROR

@lru_cache(None)
def C(x):
    return (1-x*x)/(1+x*x)

@lru_cache(None)
def S(x):
    return 2*x/(1+x*x)

def squares(a,b):
    return max(0,a,-b)**2, max(a*a,b*b)

def product_upper(a,b,c,d):
    return max(a*c,a*d,b*c,b*d)

def geometric_leaf(lo,hi):
    x,y=lo[:2]
    X,Y=hi[:2]
    # Valid ordered angles obey x<=y and y^2+2xy<=1.
    if x>Y or y*y+2*x*y>1:
        return 'angle'
    q,s,t=lo[2:]
    Q,A,B=hi[2:]
    ss,SS=squares(s,A)
    tt,TT=squares(t,B)
    if ss+tt>1:
        return 'disk'
    d,D=S(q),S(Q)  # low and high altitude
    r,R=C(Q),C(q)  # low and high horizontal radius
    # 2|t|/(1+s^2+t^2) increases in |t| for |t|<=1.
    if min((r*C(Y))**2,4*tt/(1+SS+tt)**2)>=F(24,25):
        return 'caps'

    # For each base edge bound the x and y components of n_i+n_j
    # by [u,U],[v,V], and ||n_i+n_j||^2/4 by [z,Z].
    edges=[
        (S(y),S(Y),1-C(y),1-C(Y),y*y/(1+y*y),Y*Y/(1+Y*Y)),
        (-S(X),-S(x),1-C(x),1-C(X),x*x/(1+x*x),X*X/(1+X*X)),
        (S(y)-S(X),S(Y)-S(x),-C(y)-C(x),-C(Y)-C(X),
         (1-X*Y)**2/((1+X*X)*(1+Y*Y)),(1-x*y)**2/((1+x*x)*(1+y*y)))
    ]
    for u,U,v,V,z,Z in edges:
        w=product_upper(u,U,s,A)+product_upper(v,V,t,B)
        # d*r=d*sqrt(1-d^2) increases here (D<1/sqrt(2)).
        lhs=2*max(d*R*w,D*r*w)
        b=d-1+(1+d)*(ss+tt)
        rhs=d*d*(1+d-(1-d)*min(1,SS+TT))+min(z*r*r*b,Z*R*R*b)
        if lhs<rhs:
            return 'side'
    raise ValueError('no permitted exclusion or cap test',lo,hi)

def quadratic(a,b,c,l,h):
    """Exact minimum of a x^2 + b x + c on a closed interval."""
    low=min((a*l+b)*l,(a*h+b)*h)+c
    if a>0 and 2*a*l<=-b<=2*a*h:
        return c-F(b*b,4*a)
    return low

def projection(M,lo,hi,apex_used):
    # Each of four coefficients has uncertainty <= ERROR/SCALE.
    # Subtract 4*ERROR and require an additional 10^(-6) uniform margin.
    guard=4*ERROR+SCALE//10**6
    x,y=lo[:2]
    X,Y=hi[:2]
    q,Q=lo[2],hi[2]
    if len(M) != 4 or len(lo) != 5:
        raise ValueError("invalid dimensions")
    # At fixed x or y, a positive projection on the endpoints of the
    # height arc gives the same lower bound throughout the arc.
    for p in {q,Q}:
        r,d=C(p),S(p)
        for i,(l,h,sign) in [(0,(y,Y,1)),(2,(x,X,-1))]:
            m,u,v,w=M[i]
            k=w*d-m-guard
            # Multiply by 1+z^2 for the varying planar angle parameter z.
            if quadratic(k+r*v,2*sign*r*u,k-r*v,l,h)<0:
                raise ValueError('planar angle failed',lo,hi,i)
        m,u,v,w=M[1]
        if r*v+d*w<m+guard:
            raise ValueError('second label failed')
    if not apex_used:
        # Its exact zero vector and mass give 0 >= 0 over the whole box.
        if M[3] != [0,0,0,0]:
            raise ValueError("nonzero fourth row")
    else:
        m,u,v,w=M[3]
        # Multiply by 1+s^2+t^2 to separate the last two quadratics.
        a=w-m-guard
        f=quadratic(a,2*u,0,lo[3],hi[3])+quadratic(a,2*v,0,lo[4],hi[4])
        if f<w+m+guard:
            raise ValueError('fourth label failed',lo,hi)

def traverse(node,lo,hi,counts):
    if type(node)==list:
        i,left,right=node
        if type(i)!=int or not 0<=i<len(lo):
            raise ValueError('bad split')
        mid=((lo[i]+hi[i])/2,)
        traverse(left,lo,hi[:i]+mid+hi[i+1:],counts)
        traverse(right,lo[:i]+mid+lo[i+1:],hi,counts)
    elif node=='p':
        counts[geometric_leaf(lo,hi)]+=1
    elif type(node)==dict and node.get("scale")==SCALE:
        M=verify(node)
        apex_used = node['extra'][3] != 0 or any(
            weight and 3 in labels for key in 'ABC'
            for weight,_,labels,_ in node[key])
        projection(M,lo,hi,apex_used)
        counts['four active' if apex_used else 'zero apex']+=1
    else:
        raise ValueError('unknown leaf')

def no_float(x):
    raise ValueError('noninteger data')

def main():
    with gzip.open(Path(__file__).with_name('tetrahedra.json.gz'),'rt',encoding='ascii') as f:
        data=json.load(f,parse_float=no_float,parse_constant=no_float)
    if data.get("format") != "werner-tetrahedra-universal-v1":
        raise ValueError("wrong certificate format")
    start=(F(0),F(0),F(0),F(-1),F(-1))
    end=(F(29,50),F(1),F(43,250),F(1),F(1))
    counts=Counter()
    traverse(data['tree'],start,end,counts)
    print('Tetrahedra,',sum(counts.values()),'boxes:',dict(sorted(counts.items())))
    print('List boxes:',counts['four active']+counts['zero apex'])
    print('PASS. All four projections certified in each list box.')
    print('The margin is at least 1/1000000 on tested nonzero rows. Structural zeros attain equality.')

if __name__=='__main__':
    main()
