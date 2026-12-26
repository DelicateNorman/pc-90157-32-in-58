"""Independent determinant-level tests, with complex unequal-degree mixtures."""
import numpy as np
from itertools import combinations
from functools import lru_cache
from math import comb
rng=np.random.default_rng(88110)
n=8
def sign(a,b):
    if a&b:return 0
    return (-1)**sum((a>>i&1)*(b%(1<<i)).bit_count() for i in range(n))
labels=[tuple(sum(1<<i for i in I) for I in combinations(range(n),d)) for d in range(n+1)]
cnt=[len(a) for a in labels]
idx={a:j for seq in labels for j,a in enumerate(seq)}
eye=lambda d:np.eye(cnt[d])
def dagger(A):return A.conj().T
def norm2(A):return np.vdot(A,A).real
def rand(d):
    a=rng.normal(size=cnt[d])+1j*rng.normal(size=cnt[d]);return a/np.linalg.norm(a)
@lru_cache(None)
def arrays(h,k):
    L=np.zeros((cnt[h],cnt[k]),int)
    S=np.zeros_like(L)
    for i,a in enumerate(labels[h]):
        for j,b in enumerate(labels[k]):
            if not a&b:S[i,j]=sign(a,b);L[i,j]=idx[a|b]
    return L,S
def split(x,d,h):
    L,S=arrays(h,d-h)
    return x[L]*S
def wedge(x,y,d,h):
    L,S=arrays(d,h);a=np.zeros(cnt[d+h],complex)
    np.add.at(a,L,S*x[:,None]*y[None,:])
    return a
def star(x,d):
    a=np.zeros(cnt[n-d],complex)
    for i,b in enumerate(labels[d]):
        c=(1<<n)-1-b
        a[idx[c]]=x[i].conj()*sign(b,c)
    return a
def red(x,d,h):
    a=split(x,d,h);return a@dagger(a)
def gamma(A,x,d):
    a=A@split(x,d,1)
    L,S=arrays(1,d-1)
    y=np.zeros(cnt[d],complex);np.add.at(y,L,S*a);return y
def dist(a,b):return np.max(abs(a-b))
def measure(triples):
    U=sum(w*red(z,d,2) for w,z,d in triples)
    assert dist(sum(w*red(z,d,1) for w,z,d in triples),np.eye(n)/3)<1e-12
    y,g=np.linalg.eigh(U)
    g=g[:,-3:];y=y[-3:]
    G=[split(u,2,1) for u in g.T]
    E=[a@dagger(a) for a in G]
    A=sum(E);P=sum(v*a for v,a in zip(y,E))
    err=0
    def stats(z,d):
        X=split(z,d,1)
        M=np.zeros_like(X)
        for B,u in zip(G,g.T):
            a=u.conj()@split(z,d,2)
            for j in range(n):M[j]+=wedge(B[j],a,1,d-2)
        return M@dagger(X),norm2(M)
    direct=dual=cost=diff=0
    for w,z,d in triples:
        D,a=stats(z,d)
        H,b=stats(star(z,d),n-d)
        direct+=w*D;dual+=w*H;cost+=w*(a+b)/2
        diff+=w*sum(norm2(gamma(B@dagger(C),z,d)-(2/3)*(i==j)*z) for i,B in enumerate(G) for j,C in enumerate(G))/2
    rhs=sum(y)+3/9+np.trace(P@A + A@A/6)-diff
    return max(dist(direct,P),dist(dual,P+A/3),abs(cost-rhs))
def random_ensemble():
    # Use diagonal phase cycling and random basis changes of weighted frames.
    result=[]
    for d,w in [(2,2/3),(4,1/3)]:
        x=rand(d)
        for i in range(n):
            a=np.zeros_like(x)
            for j,b in enumerate(labels[d]):
                c=((b<<i)|(b>>(n-i)))%256
                a[idx[c]]=x[j]*(-1)**((b>>(n-i)).bit_count())
            for l in range(n):
                z=a*np.array([np.exp(2j*np.pi*l*sum(j for j in range(n) if b>>j&1)/n) for b in labels[d]])
                result.append((w/n**2,z,d))
    return result
def gram(a,b,h):
    x=rand(a);y=rand(b)
    T=[np.trace(red(x,a,j)@red(y,b,j)) for j in range(min(a,b)+1)]
    cross=sum((-1)**j*comb(j,h)*z for j,z in enumerate(T))
    diag=sum((-1)**j*comb(a-j,h)*z for j,z in enumerate(T))
    actual=total=0
    for u,v in zip(split(x,a,h),split(y,b,h)):
        left=wedge(u,y,a-h,b)
        right=wedge(x,v,a,b-h)
        actual+=np.vdot(left,right);total+=norm2(left)
    return max(abs(cross-actual),abs(total-diag))
if __name__=='__main__':
    err=max(gram(a,b,h) for a,b in [(2,4),(4,4),(2,6)] for h in range(2,a+1,2) for _ in range(20))
    print('80 paired Gram tests',err,flush=True)
    assert err<1e-12
    err=max(measure(random_ensemble()) for _ in range(8))
    print('8 mixed ensembles, 128 states each',err)
    assert err<1e-12
