"""Regression checks for the normalized decoders in Appendices C and D. Requires NumPy."""
from itertools import product
from fractions import Fraction as Q
from math import cos, sin, sqrt, pi
import numpy as np

def check_cycles():
    for a,b,c in product([-1,1],repeat=3):
        t=[a,-b,-a,-c]
        for mask in range(1,16):
            x=[u for k,u in enumerate(t) if mask&(1<<k)]
            edges=list(zip(x,x[1:]+x[:1]))
            g=[Q((1+v)*(1-w),4) for v,w in edges]
            h=[Q((1-v)*(1+w),4) for v,w in edges]
            assert sum(g)==sum(h)==int(len(set(x))>1)
            r=[Q(i+1,sum(range(1,len(x)+1))) for i in range(len(x))]
            q=[u+v*(1-sum(g)) for u,v in zip(g,r)]
            qneg=[u+v*(1-sum(h)) for u,v in zip(h,r)]
            assert min(q)>=0 and sum(q)==1 and all((s-y)/2==Q(v-w,4) for s,y,(v,w) in zip(q,qneg,edges))
            if mask==15: assert q==[Q((1+a)*(1+b),4),Q((1+a)*(1-b),4),Q((1-a)*(1+c),4),Q((1-a)*(1-c),4)]
    print('All 120 retained cycles and sign strings passed')

def check_caps(k):
    # In local coordinates e, e1, e2 are the three coordinate axes.
    rng=np.random.default_rng(9231+k)
    sizes=rng.integers(2,7,size=2) if k else (2,2)
    u=rng.uniform(0,.14) if k else 0
    g=np.array([cos(u),sin(u),0])
    signs=np.repeat([1,-1],sizes)
    n=sum(sizes)
    if k:
        b0=[]; w0=[]
        for size in sizes:
            p=rng.dirichlet(np.ones(size))
            w=rng.normal(size=(size,2))
            w-=p@w
            w*=rng.uniform(.005, .2005-u)/np.linalg.norm(w,axis=1).max()
            b0.extend(p); w0.extend(w)
        b0=np.array(b0)
    else:
        b0=np.full(4,.5)
        w0=np.array([[20,0],[-20,0],[0,20],[0,-20]])/99
    xi=np.sqrt(1+(np.array(w0)**2).sum(axis=1))-1
    wvec=np.column_stack((np.zeros(n),w0))
    e=np.array([1,0,0])
    pts=(signs[:,None]*e+wvec)/(1+xi)[:,None]
    assert np.min(np.abs(pts@g))>=sqrt(24/25)
    m=1/(b0@(1+xi)); beta=m*b0; mu=beta*(1+xi)
    assert abs(mu.sum()-1)<1e-12 and np.linalg.norm(mu@pts)<1e-12
    h=1/(2*m)-1
    D=np.array([beta[signs==-i]@xi[signs==-i]/m for i in signs])
    def X(t):
        r=1-t*h
        return beta[:,None]*np.column_stack((r+xi+t*D,r*signs[:,None]*e+(1-t)*wvec))
    P,Pp,B=X(8/5),X(2/5),X(-4/5)
    def same(a,b): assert np.max(abs(a-b))<2e-12
    same((2*B+P)/3,mu[:,None]*np.column_stack((np.ones(n),pts)))
    same((B+P)/2,Pp)
    for t,Y in ((8/5,P),(2/5,Pp)):
        total=np.zeros_like(Y)
        for i,j in product(np.flatnonzero(signs==1),np.flatnonzero(signs==-1)):
            z=beta[i]*beta[j]/m*((1-t*h)*e+(1-t)*(wvec[i]-wvec[j]))
            total[i]+=np.r_[np.linalg.norm(z),z]
            total[j]+=np.r_[np.linalg.norm(z),-z]
        same(total[:,1:],Y[:,1:])
        assert np.min(Y[:,0]-total[:,0])>-2e-12
    A=11*max(D); c=cos(pi/24); s=sin(pi/24)
    L=1+.8*h-A*c; w=2*m*A
    for rho in [1/12,rng.uniform(1/12,2/3),2/3]:
        deficits=B[:,0]-beta*(L+A*(1-rho))
        assert min(deficits-beta*(xi+max(D)/60))>-1e-12
        fill=deficits/deficits.sum()
        out=np.zeros_like(B)
        raw=np.zeros_like(B)
        aux=np.zeros(4)
        for a,b in product([-1,1],repeat=2):
            q2=beta/(4*m)*(1+signs*a)*(1+signs*b)
            q2_aux=(1-a*b)/2
            assert min(q2)>=0 and q2_aux>=0
            same(q2.sum()+q2_aux,1)
            # Code 5 at m=12, with each cap label split among its outcomes.
            edges=np.array([(1+a)*(1+b),(1-a)*(1-b)])/4
            same(q2,edges[(signs<0).astype(int)]*beta/m)
            col=w*np.array([(rho if a!=b else 1-rho)/2,(a+b)*c/4,(a-b)*s/4,0])
            raw+=np.outer(q2,col)
            aux+=q2_aux*col
            q=q2+fill*q2_aux
            assert abs(q.sum()-1)<1e-12 and min(q)>-1e-12
            out[:,0]+=w*(rho if a!=b else 1-rho)*q/2
            out[:,1:]+=w*np.outer(q,[(a+b)*c,(a-b)*s,0])/4
        for s0,s1,s2 in product([-1,1],repeat=3):
            V=np.array([0,s1,s2])
            q3=beta/(1-w)*(1+signs*s0)*(L+1.8*(wvec@V))
            q3_aux=1-2*m*L/(1-w)
            assert min(q3)>-1e-12 and q3_aux>=-1e-12
            same(q3.sum()+q3_aux,1)
            col=(1-w)*np.array([1,s0,s1,s2])/8
            raw+=np.outer(q3,col)
            aux+=q3_aux*col
            q=q3+fill*q3_aux
            assert abs(q.sum()-1)<1e-12 and min(q)>-1e-12
            out[:,0]+=(1-w)*q/8
            out[:,1:]+=(1-w)*np.outer(q,s0*e+V)/8
        same(raw[:,0],B[:,0]-deficits)
        same(raw[:,1:],B[:,1:])
        same(aux,np.array([deficits.sum(),0,0,0]))
        same(out,B)

if __name__=='__main__':
    check_cycles()
    for k in range(1001): check_caps(k)
    print('All 1001 two-cap POVMs passed with three choices of disagreement probability')
