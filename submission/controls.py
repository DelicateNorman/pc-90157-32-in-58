"""Coverage, transfer identities and rejection tests independent of the search."""
from fractions import Fraction as F
from math import comb, factorial, prod
from itertools import permutations
import verify, replay

def value(j):
    return prod(F(factorial(29-p),factorial(p)) for p in j)/factorial(29)

def reject(f,*args):
    try:f(*args)
    except (AssertionError,StopIteration,ValueError):return 1
    raise RuntimeError('accepted corrupted record')

def check():
    cuts=[F(224,29),F(900,29),F(22400,261),F(47600,261),F(45696,145),F(198968,435),F(1136960,2001),F(406980,667)]
    for r in range(1,16):
        j=r,16-r,13
        assert value(j)==cuts[min(r,16-r)-1]
        for a,b,c in permutations(j):
            assert value(j)==F(comb(a+b,a)**2*comb(29,c),comb(29,a)*comb(29,b))
    comparisons=terms=0
    data=verify.load()
    assert verify.triples==replay.triples==[(k,16-k,13) for k in range(3,9)]
    seen=set()
    bad=0
    for i,j in enumerate(verify.triples):
        for a,c in permutations(range(3),2):
            for q in range(1,3+(i>0)):
                k=list(j)
                k[a]-=q
                k[c]+=q
                k=tuple(sorted(k))
                assert verify.prefix_move(j,a,c,q)==(sum(k[:2])<=15 or k in seen or k==j)
                assert value(k)/value(j)==F(comb(j[a],q)*comb(29-j[a]+q,q),
                                            comb(j[c]+q,q)*comb(29-j[c],q))
                comparisons+=1
        # Independent inversion on every mixed or self string and every coefficient.
        for a,b in {(2*s,2*t) for s in j for t in j if s<=t}:
            for h in range(a+1):
                T=[sum((-1)**p*comb(a-h,p)*comb(b-h,p)*comb(h,l-p)
                       for p in range(l+1)) for l in range(a+1)]
                for d in range(b+1):
                    S=sum((-1)**l*comb(b-l,d)*v for l,v in enumerate(T))
                    assert S==(comb(b-h,d-h)*comb(a+b-d-h,a-h) if d>=h else 0)
                    terms+=1
        v,tree,lp,w,den,I,Y=data[i]
        assert len(Y)==[784,819,804,807,816,843][i]
        for a in j:
            for q in range(2,3+(i>0)):
                assert a+q<=15 or tuple(sorted([q,a,29-a-q])) in seen
        assert (verify.raw(i,[F(*p)for p in w],*verify.settings(i)[2:4])[1].count(3)
                >= 3*(1+(i>0)))
        for module in (verify,replay):
            bad+=reject(module.verify,i,w,den,I,Y+[0,0])
            bad+=reject(module.verify,i,w,den,I,Y[:-1])
            bad+=reject(module.verify,i,w,den,[I[0]]*len(I),Y)
            bad+=reject(module.verify,i,w,den,I,Y[:-1]+[Y[-1]+1])
            bad+=reject(module.verify,i,w,den,I,Y[:6]+[0]+Y[7:])
            bad+=reject(module.bound,i,[500000000]+v[1:],tree,lp,w)
            bad+=reject(module.bound,i,v,tree,lp,[[1,1]]+w[1:])
            bad+=reject(module.bound,i,v,tree,[[-10**12]*len(lp[0])]+lp[1:],w)
            test=verify.boxes if module==verify else replay.treecheck
            bad+=reject(test,[None],j,[a//10**6 for a in v[1:]],F(verify.thresholds[i][0],1000))
            if i==5:
                sector=verify.branches if module==verify else replay.sector
                for d in [1,2,3]:
                    rec=lp[d]
                    bad+=reject(sector,i,d,rec+[rec[0]])
                    bad+=reject(sector,i,d,rec[:-1])
                    h=next(k for k,entry in enumerate(rec) if type(entry[0])==list)
                    a,b=rec[h]
                    bad+=reject(sector,i,d,rec[:h]+[[a,[0]+b[1:]]]+rec[h+1:])
                    bad+=reject(sector,i,d,rec[:h]+[[[-10**17]+a[1:],b]]+rec[h+1:])
        seen.add(j)
    print('All 15 cuts, 102 move destinations, transfer coefficients, corruptions rejected',
          15,comparisons,terms,bad)
if __name__=='__main__':check()
