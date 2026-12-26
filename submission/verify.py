"""Raw-trace checks at 58 orbitals. Use Python 3.10+ with assertions enabled."""
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from math import comb,prod
import gzip,json
from itertools import product
from math import isqrt
F=Q=K
def C(n,k):
    return K(comb(n,k))


def cap(m,q,eta,d):
    n=m-q
    D=K((q+1)*n,m)
    assert 1<d<=D
    if d==D:return 0
    Z=m*(D-1+eta**2)
    L=Z/d
    if 4*(q+1)*d*(d-1)>=q*Z:return 1
    J=q*(1-d/(q+1))
    if 4*(q+1)**2*J<=q*q*L and L*J<q*q:return 2
    J=n*(n-d)/(n-1)
    assert n>1 and 4*J<=L and L*J<n*n
    return 3



class Row(dict):
    def __add__(self,y):
        if y==0:
            return self
        z=Row(self)
        for k,a in y.items():
            z[k]=z.get(k,0)+a
        return z
    __radd__=__add__

    def __mul__(self,c):
        return Row((k,c*v) for k,v in self.items())
    __rmul__=__mul__

    def __sub__(self,y):
        return self+y*(-1)

    def __truediv__(self,c):
        return self*(K(1)/c)


one=Row({():K(1)})



def pd(y,sizes):
    i=5
    for n in sizes:
        if n==1:assert y[i]>0
        else:
            a=[[y[i+max(j,k)*(max(j,k)+1)//2+min(j,k)] for k in range(n)] for j in range(n)]
            s=1
            for k in range(n):
                assert a[k][k]>0
                for p in range(k+1,n):
                    for q in range(k+1,n):
                        a[p][q],rem=divmod(a[p][q]*a[k][k]-a[p][k]*a[k][q],s)
                        assert rem==0
                s=a[k][k]
        i+=n*(n+1)//2
    assert i==len(y)



def direction(tau,x):
    a=F(1,3)
    return (a+tau*x)/(a+(x-a)**2/(1-a)+tau*x*x/a)



def up(x):
    assert x>=0
    return F(1+isqrt((x*10**16).numerator//(x*10**16).denominator),10**8)



def monotone(tau,x):
    # Increasing powers of t-x in the denominator and derivative numerators.
    c=F(3,2)+3*tau
    q=[F(1,2)-x+c*x*x,2*c*x-1,c]
    n=[tau*c*x*x+2*c*x/3-F(1,3)-tau/2,2*tau*c*x+2*c/3,tau*c]
    w=[(tau+c/3)*x*x-tau*x-F(1,6),2*(tau+c/3)*x-tau,tau+c/3]
    second=[0]*4
    for i,a in enumerate(n):
        for j,b in enumerate(q):
            if i+j:second[i+j-1]+=(2*j-i)*a*b
    assert min(q+n+w+second)>0



def parameters(r,k,l,v,w):
    j=(r,k,l)
    m=sum(j)
    assert len(v)==4 and all(type(x) is int for x in v)
    s,*etas=[K(x,10**9) for x in v]
    o=[K(q,m-q) for q in j]
    p=[C(q,2)/C(m-q,2) for q in j]
    assert K(1,2)<s<1 and s*s-s+2*prod(o)>0
    assert s*s>p[0]*p[1] and s**3>s*sum(p[i]*p[i-1] for i in range(3))+2*prod(p)
    y=3*s/(2-s)
    for i,e in enumerate(etas):
        z=(y-e)**2
        assert 0<e<min(1,y) and z<4*e and (4*e-z)**2>o[i-1]*o[i-2]*(4-z)**2
    assert len(w)==6 and all(type(h) is int and h>0 for pair in w for h in pair)
    d=[K(x,y) for x,y in w]
    checks=[cap(m,q,e,h) for q,e,h in zip((*j,*(m-x for x in j)),etas*2,d,strict=True)]
    return d,checks



I=range(3)


def positive(M):
    for i in range(6):
        assert M[i][i]>0
        for j in range(i+1,6):
            y=M[j][i]/M[i][i]
            for k in range(i+1,6):M[j][k]-=y*M[i][k]


def node(L,R,data,K,P):
    assert len(data)==16 and all(type(v)==int for v in data)
    a,b,c,q,beta=data[:3],data[3:6],data[6:9],data[9:15],data[15]
    assert min(a)>0 and beta>=0 and R[3]-L[3]<=1
    def test(level,x):
        M=[[Q(0)]*6 for _ in range(6)]
        for i,k in enumerate(K):
            M[i][i]=M[i+3][i+3]=Q(2*a[i]*comb(sum(K)-k,level),comb(k,level))
            j,l=(i+1)%3,(i+2)%3
            M[j][l]=M[l][j]=Q(b[i])
            M[3+j][3+l]=M[3+l][3+j]=Q(-b[i])
            M[j][3+l]=M[3+l][j]=M[3+j][l]=M[l][3+j]=Q(c[i])
        if level==1:
            h=[(sum(K)-k)*v/18 for k,v in zip(K,x)]+[0]*3
            for i in range(6):
                for j in range(6):
                    M[i][j]+=q[i]*h[j]+h[i]*q[j]
        positive(M)
    test(2,None)
    for x in product(*zip(L[:3],R[:3])):test(1,x)
    for t in (L[3],R[3]):
        u,v=2*t/(1+t*t),(1-t*t)/(1+t*t)
        lin=[u*b[i]+v*c[i] for i in I]
        assert sum(max(z*m,z*n) for z,m,n in zip(lin,L,R))<0
        for w in product(range(3),repeat=3):
            x=[(L[i],(L[i]+R[i])/2,R[i])[w[i]] for i in I]
            y=[(L[i]**2,L[i]*R[i],R[i]**2)[w[i]] for i in I]
            z=sum(a[i]*(1-y[i])+lin[i]*x[i]-b[i]*x[i-1]*x[i-2] for i in I)
            assert z+beta*(sum(y)-P)<0


def boxes(tree,K,ETA,P):
    m=sum(K)
    g=[Q(k-2,m-k-2) for k in K]
    assert sum(g[i]*g[i-1] for i in I)<1
    it=iter(tree)
    stats=[0,0]
    def visit(L,R):
        entry=next(it)
        if entry is None:
            assert sum(t*t for t in R[:3])<P
            stats[0]+=1
        elif type(entry)==int:
            assert 0<=entry<=3
            i=entry
            m=(L[i]+R[i])/2
            visit(L,R[:i]+[m]+R[i+1:])
            visit(L[:i]+[m]+L[i+1:],R)
        else:
            node(L,R,entry,K,P)
            stats[1]+=1
    visit([Q(0)]*3+[Q(-1)],[Q(x,1000) for x in ETA]+[Q(1)])
    assert next(it,it) is it
    return tuple(stats)



def prefix_move(j,a,c,q):
    dest=sorted(t+q*((i==c)-(i==a)) for i,t in enumerate(j))
    return (dest[2],-dest[0])>=(j[2],-j[0])

def settings(r):
    assert 0<=r<len(triples)
    P,loss,x=thresholds[r]
    prices,rank=counts[r]
    j=triples[r]
    H=sum(K(t*(30-t),87)for t in j)-K(loss,1000)
    return j,K(P,1000),H,K(x,100),prices,rank

def raw(r,caps,top,edge,case=0):
    Hmax=4 if r==0 else 6
    index=r
    r,k,l=triples[index]
    j=(r,k,l)
    b=[2*t for t in j]
    m=sum(j)
    N=2*m
    limits,ulim=caps[:3],caps[3:]

    deg=b[2]
    def owntrace(t):
        i=min(t,deg-t)
        return Row({(2,2,i):K(1)}) if i else one

    @cache
    def T(s,t,h):
        s,t=sorted((s,t))
        if h>min(b[s],b[t]):return Row()
        if s==t==2:
            return owntrace(h)
        if s==t:h=min(h,b[s]-h)
        return Row({(s,t,h):K(1)}) if h else one

    @cache
    def S(s,t,h):
        return sum(T(s,t,i)*((-1)**i*C(b[t]-i,h)) for i in range(b[min(s,t)]+1))

    @cache
    def w(s,t,h):
        a,d=b[s],b[t]
        return (S(s,t,h)-sum(w(s,t,i)*(C(d-i,h-i)*C(a+d-h-i,a-i))
                              for i in range(h)))/C(a+d-2*h,a-h)

    @cache
    def Q(s,t,h):
        return T(s,t,h)-sum(Q(s,t,i)*(comb(i,h)**2/C(N-b[s]-b[t]+2*i,i-h))
                            for i in range(h+1,b[s]+1))

    @cache
    def M(s,t,h):
        return T(s,t,h)-sum(M(s,t,i)*(C(b[s]-i,h-i)*C(b[t]-i,h-i)/C(N-2*i,h-i))
                            for i in range(h))

    F=S(0,1,0)
    trial=comb(r+k,r)*C(m-k,r)/C(m,r)
    f=trial
    E=[sum(T(s,t,1) for t in range(3))-one*b[s] for s in range(3)]
    E.extend([S(0,2,0)-F,S(1,2,0)-F])

    @cache
    def H(a,h):
        s,t=[v for v in range(3) if v!=a]
        p=m-j[a]
        cap=C(p,h//2)*C(j[a]+h//2,h//2)/C(m,h//2)
        if h==2:cap=limits[a]
        d=C(2*p,h)
        v=[C(b[s],h),C(b[t],h)]
        X=sum(T(s,t,i)*((-1)**i*comb(i,h)) for i in range(h,b[s]+1))
        G=[[S(t,s,h),X],[X,S(s,t,h)]]
        B=[[G[i][l]/f-(F-one*f)*(v[i]*v[l]/(d*f)) for l in range(2)]
           for i in range(2)]
        B=[row+[one*vi] for row,vi in zip(B,v)]+[[one*vi for vi in v+[d]]]

        def hole(y,q):
            return sum(T(y,a,i)*((-1)**i*C(b[y]-i,q-i)) for i in range(q+1))
        z=sum(hole(a,i)*((-1)**i*C(2*p-i,h-i)) for i in range(h+1))
        P=[[T(s,s,h),T(s,t,h),hole(s,h)],[T(t,s,h),T(t,t,h),hole(t,h)],
           [hole(s,h),hole(t,h),z]]
        return [[B[i][l]-P[i][l]/cap for l in range(3)] for i in range(3)]

    def G(a,i=0,l=0):
        D=H(a,2)
        c=[C(j[t],2)/C(m-j[a],2) for t in range(3) if t!=a]
        return D[i][l]-D[2][l]*c[i]-D[i][2]*c[l]+D[2][2]*(c[i]*c[l])

    rows=E+[F-one*f,one]
    if r==k:rows.append(T(0,1,2*r)-one)
    if k==l:rows.append(T(1,2,2*k)-one)
    for s,t in [(0,1),(0,2),(1,2)]:
        for i in range(b[s]+1):
            rows.extend([w(s,t,i),Q(s,t,i)])
    for s,t in [(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]:
        for h in range(4,Hmax+1,2):
            if not prefix_move(j,s,t,h//2):continue
            moved=j[s]-h//2
            a=3-s-t
            ratio=C(moved+j[a],moved)*C(m-j[a],moved)/C(m,moved)/trial
            for i in range(3):
                hole=sum(T(t,i,u)*((-1)**u*C(b[i]-u,h-u)) for u in range(h+1))
                rows.append(hole*ratio-T(s,i,h))
    for i in range(2):
        if 2*j[i]>15:continue
        a=j[i]
        rows.append(one*(C(2*a,a)*C(m-a,a)/C(m,a))-S(i,i,0))
    for i in (0,1):
        for h in range(0,b[i]+1,2):rows.append(w(i,i,h))

    @cache
    def own(h):
        return (sum(owntrace(i)*((-1)**i*C(deg-i,h)) for i in range(deg+1))
                -sum(own(i)*(C(deg-i,h-i)*C(2*deg-h-i,deg-i)) for i in range(h)))/C(2*deg-2*h,deg-h)

    @cache
    def proj(h):
        return owntrace(h)-sum(proj(i)*(C(deg-i,h-i)**2/C(N-2*i,h-i)) for i in range(h))

    for h in range(0,deg+1,2):rows.append(own(h))
    for h in range(b[1]+1,deg+1):rows.append(proj(h))
    sizes=[1]*(len(rows)-5)

    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(2,lambda i,l:M(i,l,1))
    for h in range(2,b[0]+1):block(3,lambda i,l:M(i,l,h))
    for h in range(b[0]+1,b[1]+1):block(2,lambda i,l:M(i+1,l+1,h))
    for a in range(3):
        block(2,lambda i,l:G(a,i,l))
        for h in range(4,1+Hmax,2):block(3,lambda i,l:H(a,h)[i][l])
    @cache
    def gram(i,l):
        i,l=sorted((i,l))
        if i==0:
            if l==0:return one*C(N,2)
            if l<=3:return one*C(b[l-1],2)
            return one*(N-1)*b[l-4]/K(2)
        if l<=3:return T(i-1,l-1,2)
        if i<=3:return T(i-1,l-4,1)*(b[i-1]-1)/K(2)
        return (T(i-4,l-4,1)*(N-2)+one*b[i-4]*b[l-4])/K(4)
    @cache
    def L3(i,l,t):
        i,l,t=sorted((i,l,t))
        return gram(l,t) if i==0 else Row({(3,i,l,t):K(1)})
    def Z(a,i,l):
        return L3(i,l,a+4) if a<2 else gram(i,l)-L3(i,l,4)-L3(i,l,5)
    def D(a,i,l):return gram(i,l)+L3(i,l,a+1)-2*Z(a,i,l)
    for a in range(3):
        s,t=[h for h in range(3) if h!=a]
        q=j[a]
        def inv(i,l):
            if i<2:
                if i==l:
                    u=(s,t)[i];w=(t,s)[i]
                    g=S(w,u,2)
                else:g=sum(T(s,t,h)*((-1)**h*comb(h,2)) for h in range(2,b[s]+1))
                return g/f-(F-one*f)*(C(b[(s,t)[i]],2)*C(b[(s,t)[l]],2)/C(N-b[a],2)/f)
            if l<2:return gram(i-2,(s,t)[l]+1)
            return D(a,i-2,l-2)
        def lift(fn,V):
            @cache
            def tab(i,l):return fn(max(i,l),min(i,l))
            def g(i,l):return sum(tab(s,t)*(u*v) for s,u in V[i].items() for t,v in V[l].items())
            block(len(V),g)
        cols=[Row({i:K(1)}) for i in range(6)]
        for i in [1,2,3]:
            cols[i]=cols[i]-cols[0]*(C(j[i-1],2)/C(m,2))
        for i in [4,5]:cols[i]=cols[i]-cols[0]*K(j[i-4],m)
        V=[Row({i:K(1),2:-C(j[u],2)/C(m-q,2)}) for i,u in enumerate((s,t))]
        V+=[Row({u+2:t0 for u,t0 in col.items()}) for col in cols]
        lift(inv,V)
        def sub(fn):lift(fn,cols)

        sub(lambda i,l:L3(i,l,a+1))
        sub(lambda i,l:gram(i,l)*limits[a]-D(a,i,l))
        sub(lambda i,l:gram(i,l)*ulim[a]-L3(i,l,a+1))
        sub(lambda i,l:Z(a,i,l)*(m+1-q)-L3(i,l,a+1))
        sub(lambda i,l:(gram(i,l)-Z(a,i,l))*(q+1)-D(a,i,l))
        for u in (s,t):
            if not prefix_move(j,u,a,1):continue
            ratio=K(j[u]*(m-j[u]+1),(q+1)*(m-q))
            sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))

    # Mean of the three two-particle removal matrices.
    p=K(sum(comb(t,2) for t in j),3*comb(m,2))
    def mean(i,l):
        return sum(L3(i,l,t) for t in (1,2,3))/3
    block(6,lambda i,l:gram(i,l)*top-mean(i,l))
    v=[-p]+[K(1,3)]*3
    price=sum((gram(i,l)*edge-mean(i,l))*(x*y)
              for i,x in enumerate(v) for l,y in enumerate(v))
    block(1,lambda i,l:price+one*((top-p)**2*(top-edge)))
    return rows,sizes

from math import factorial,isqrt
def grid(s,b):
    return K(isqrt(int(s*b*b))+1,b)

def branches(index,d,tree):
    assert index==5 and 1<=d<=3
    j=triples[index]
    n=29-d
    paired=C(j[0]+j[1],j[0])*C(29-j[1],j[0])/C(29,j[0])
    P=K(thresholds[index][0],1000)
    eta=[K(e,1000) for e in eta58[index]]
    # Entries are (slot, outside count, primitive degree, raising index).
    L=[(i,v,l,(2*k-v-l)//2)for i,k in enumerate(j)for v in range(2*d+1)
       for l in range(v%2,min(2*k-v,2*n-2*k+v)+1,2)]
    tests=[];parts=[];initial=[]
    for pos,(i,v,l,r) in enumerate(L):
        if l>int(d==1):continue
        tests.append(pos)
        terms=[]
        for h,(s,u,p,a) in enumerate(L):
            if s!=(i+1)%3:continue
            for k,(t,w,q,b) in enumerate(L):
                if t!=(i+2)%3 or v+u+w!=2*d or abs(p-q)!=l:continue
                M=max(p,q)
                assert r+a+b==n-M
                Z=factorial(n-M)//(factorial(r)*factorial(a)*factorial(b))
                gamma=M if l else 1
                if M==2 and l and (u if p==2 else w) in (0,2*d):gamma=1
                ext=K(1)
                if min(v,u,w)>=2:
                    ext={(2,2,2):K(4,3)}[tuple(sorted([v,u,w]))]
                sq=Z**2*gamma*ext/(paired*C(n-l,r)*C(n-p,a)*C(n-q,b))
                terms.append((h,k,sq))
        bound=1 if l else grid(max(a[2]for a in terms),10000)
        initial.append((0,bound))
        parts.append([(h,k,grid(z,10**14)) for h,k,z in terms])
    assert len(tests)==3*(3 if d==1 else d+1)
    moves=[(a,b,q) for q in [1,2] for a in range(3)for b in range(3)
           if a!=b and prefix_move(j,a,b,q)]
    cap=K(prefix58[index][d],100)
    leaves=0;slack=cap
    def leaf(H,raw,y):
        nonlocal leaves,slack
        off=10+len(moves)
        assert len(raw)==off+3*len(tests) and len(y)==len(L)
        assert all(type(t)is int for t in raw+y) and min(raw[4:])>=0 and min(y)>0
        f=[K(v,10**11) for v in raw]
        cost=sum(f[:3])+2*d*f[3]+sum(f[4:10:2])*P+sum(x*x*z for x,z in zip(eta,f[5:10:2]))
        diag=[]
        for i,v,l,z in L:
            t=n-l-z
            val=f[i]+v*f[3]-z*(t+1)
            beta=C(n,z)/C(29,j[i]) if not l else 0
            if not l:
                val+=beta*(sum(f[4:10:2]) if v in (0,2*d) else sum(f[4+2*t] for t in range(3) if t==i or (j[t]==j[i] and index==5)) if v==2 else 0)
                if v in (0,2,2*d):val+=beta*f[5+2*i]
            for fee,(a,c,q) in zip(f[10:off],moves,strict=True):
                ratio=C(j[a],q)*C(29-j[a]+q,q)/(C(j[c]+q,q)*C(29-j[c],q))
                val+=fee*((i==a)*C(z,q)*C(t+q,q)-(i==c)*ratio*C(t,q)*C(z+q,q))/C(n,q)
            diag.append(val)
        out=[a*b for a,b in zip(diag,y)]
        for ix,(t,(a,b),terms) in enumerate(zip(tests,H,parts,strict=True)):
            high,low,charge=f[off+3*ix:off+3*ix+3]
            out[t]+=y[t]*(high-low+charge)
            cost+=high*b*b-low*a*a-charge*a*b
            for h,k,c in terms:
                rate=c*charge*(a+b)/2
                out[h]-=y[k]*rate
                out[k]-=y[h]*rate
        assert min(out)>0 and cost<3*cap,(min(out),cost-3*cap)
        leaves+=1;slack=min(slack,cap-cost/3)
    it=iter(tree)
    def visit(H):
        z=next(it,None)
        assert isinstance(z,list) and len(z)==2
        i,t=z
        if type(i) is int:
            assert 0<=i<len(H) and type(t)is int
            a,b=H[i];m=K(t,10000)
            assert a<m<b
            visit(H[:i]+[(a,m)]+H[i+1:])
            visit(H[:i]+[(m,b)]+H[i+1:])
        else:leaf(H,i,t)
    visit(initial)
    assert next(it,it)is it
    return cap,(leaves,len(L),sum(map(len,parts)),slack)


def modes(H,x,tau):
    monotone(tau,x)
    first=direction(tau,(H+x)/2)
    second=direction(tau,x)
    def gap(s,h,two=False):
        t=H+(s-1)*x+h
        v=t+K(s,3)
        cost=3*first+second if two else s*s*second
        return 3*t*t/29+3*v*v/58-t-K(s,9)-s*(t+v)/29-(cost-K(s*s,29))/4
    c=gap(3,0)
    a=(gap(4,0)-gap(2,0))/2
    b=(gap(3,1)-gap(3,-1))/2
    d,e=gap(4,0)-a-c,gap(3,1)-b-c
    g=gap(4,1)-c-a-b-d-e
    value=gap(2,0,True)
    slope=(gap(2,1,True)-gap(2,-1,True))/2
    assert min(c,a,b,d,e,g,value,slope)>0,(c,a,b,d,e,g,value,slope)
    return value,slope,c,a,b,d,e,g

def head(j,eta,P,H,tau,lp,memo):
    assert len(lp)==7
    v=[i*up(H*direction(tau,H)) for i in range(30)]
    count=0;stats=[]
    for d,row in enumerate(lp):
        if d in prefix58[triples.index(j)]:
            if d not in memo:memo[d]=branches(triples.index(j),d,row)
            cap,st=memo[d]
            v[29-d]=min(v[29-d],up(cap))
            stats.append(st)
            continue
        assert all(type(z) is int for z in row)
        n=29-d
        fees=[K(z,10**9) for z in row]
        assert min(fees[4:])>=0
        moves=[(a,b,q) for q in [1,2] for a in range(3) for b in range(3)
               if a!=b and prefix_move(j,a,b,q)]
        assert len(row)==10+len(moves)
        for i,k in enumerate(j):
            for w in range(2*d+1):
                for b in range(w%2,min(2*k-w,2*n-2*k+w)+1,2):
                    z=(2*k-w-b)//2
                    t=n-b-z
                    assert min(t,z)>=0
                    cost=fees[i]+fees[3]*w
                    beta=C(n,z)/C(29,k) if not b else 0
                    if not b:
                        cost+=beta*(sum(fees[4:10:2]) if w in (0,2*d) else fees[4+2*i] if w==2 else 0)
                        if w in (0,2,2*d):cost+=beta*fees[5+2*i]
                    for value,(a,c,q) in zip(fees[10:],moves,strict=True):
                        r=C(j[a],q)*C(29-j[a]+q,q)/(C(j[c]+q,q)*C(29-j[c],q))
                        cost+=value*((i==a)*C(z,q)*C(t+q,q)-(i==c)*r*C(t,q)*C(z+q,q))/C(n,q)
                    assert cost>=z*(1+t),(i,w,b,d,cost-z*(1+t))
                    count+=1
        upper=sum(fees[:3])+2*d*fees[3]+P*sum(fees[4:10:2])
        upper+=sum(e*e*f for e,f in zip(eta,fees[5:10:2],strict=True))
        v[n]=min(v[n],up(upper/3))
    for i in range(28,0,-1):v[i]=min(v[i],v[i+1])
    rates=[]
    for i in range(29):
        rates.append((v[i+1]-v[i],1))
        while len(rates)>1 and rates[-2][0]<rates[-1][0]:
            b,m=rates.pop()
            a,n=rates.pop()
            rates.append(((a*n+b*m)/(n+m),n+m))
    z=[q for q,r in rates for _ in range(r)]
    assert min(z)>=0 and z==sorted(z,reverse=True)
    assert all(sum(z[:i])>=v[i] for i in range(30))
    gap=H-sum(u*u for u in z)
    assert gap>0
    return (count,stats),gap

def bound(r,v,tree,lp,w):
    j,P,H,x,_,_=settings(r)
    tau=1-K(2,30-j[0])
    assert len(v)==4 and all(e%10**6==0 for e in v[1:])
    eta=[t//10**6 for t in v[1:]]
    assert tuple(eta)==eta58[r]
    _,cases=parameters(*j,v,w)
    memo={}
    checks,gap=head(j,[K(i,1000) for i in eta],P,H,tau,lp,memo)
    return boxes(tree,j,eta,P),checks,gap,cases,modes(H,x,tau)

def verify(r,w,den,I,Y,case=0):
    j,P,H,x,prices,rank=settings(r)
    assert len(w)==6 and len(I)==rank and len(Y)==prices and case==0 and den>0
    assert all(type(i) is int for i in [den,*I,*Y])
    assert all(len(p)==2 and all(type(i) is int and i>0 for i in p) for p in w)
    assert 0<=I[0]<=I[-1]<len(Y) and I==sorted(set(I))
    a=[K(*p) for p in w]
    y=[v if i in I else v*den for i,v in enumerate(Y)]
    g,h=raw(r,a,H,x,case)
    assert len(y)==len(g),(len(y),len(g))
    pd(y,h)
    V={}
    for r,c in zip(g,y,strict=True):
        for k,u in r.items():V[k]=V.get(k,0)+u*c
    assert len(V)==len(I) and not any(V.values())
    return len(y),len(h),sum(h),len(V)



triples=[(r,16-r,13) for r in range(3,9)]
thresholds=[(910,235,140),(770,235,121),(650,305,112),(550,375,108),(470,410,105),(417,563,117)]
eta58=[(878,649,649),(820,602,591),(762,579,550),(708,574,520),(658,587,501),(616,616,494)]
prefix58=[{}, {}, {}, {}, {}, {1:16391,2:16004,3:15360}]
counts=[(784,103),(819,105),(804,107),(807,109),(816,111),(843,113)]
def load():
    if not __debug__:raise RuntimeError("Assertions required")
    data=json.loads(Path(__file__).with_name('certificate.json').read_text())
    assert len(data)==len(triples)==6
    return data
def run(i,row):
    v,tree,lp,w,den,I,Y=row
    result=bound(i,v,tree,lp,w)
    counts0=verify(i,w,den,I,Y)
    print(triples[i],counts0,'prefix margin',round(float(result[2] if len(result)==5 else result[1][0]),9))
if __name__=='__main__':
    for i,row in enumerate(load()):run(i,row)
