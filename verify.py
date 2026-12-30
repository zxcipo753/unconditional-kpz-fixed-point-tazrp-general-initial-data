#!/usr/bin/env python3
"""Exact finite diagnostics for the accompanying analytic proof. Python 3.9+.
No network, file inputs, random sampling, or third-party dependencies.
This does not certify the infinite-volume probability theorem by computation.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from functools import lru_cache
from math import prod, comb, factorial
import json


def require(test, message):
    if not test:
        raise ArithmeticError(message)



# S: retained finite checks from the scalar argument.
def g(k):
    return 2 - Q(2, 2**k)


@lru_cache(None)
def q(k):
    return Q(2**(k*(k-1)//2), prod(2**i-1 for i in range(1, k+1)))


def perturb(k):
    return (-1)**(k-1)*comb(4, k-1) if 1 <= k <= 5 else 0


def score(k):
    return perturb(k) / q(k)


def dg(k):
    return g(k)*(score(k-1)-score(k)) if k else Q(0)


def finite_control():
    # Differentiate each summand of the flux of the receiving site.
    deriv = sum(perturb(k)*g(k+1)+q(k)*dg(k+1) for k in range(6))
    require(deriv == Q(-33, 256), "ordered jump response")
    require(all(q(i-1) == q(i)*g(i) for i in range(1, 16)), "weight formula")
    results = []
    for sign, exponent in product((1, -1), range(24, 28)):
        h = Q(sign, 2**exponent)
        w = [q(j)+h*perturb(j) for j in range(10)]
        rates = [Q(0)]+[w[k-1]/w[k] for k in range(1, 10)]
        ds = [b-a for a,b in zip(rates, rates[1:])]
        require(min(ds)>0 and max(y/x for x,y in zip(ds, ds[1:])) <= Q(51,100),
                "rate class")
        require(all(rates[k]==g(k) for k in range(7, 10)), "common rate tail")
        moments = [sum((w[k]-q(k))*k**m for k in range(10)) for m in range(5)]
        require(moments == [0,0,0,0,24*h], "moment response")
        # The common infinite tail cancels. Compute using the successive
        # differences d(k+1) at the arrival site, after removing the baseline.
        change = sum(w[k]*(rates[k+1]-rates[k])-q(k)*(g(k+1)-g(k))
                     for k in range(7))
        require(change*h < 0, "pair response sign")
        require(change == sum(w[k]**2/w[k+1]-q(k)**2/q(k+1) for k in range(6)),
                "unshifted part cancels")
        results.append((h, moments[-1], change))
    require(results[0][1] == Q(3,2097152), "fourth moment")
    return {"cases":len(results), "slope_times_Z":str(deriv),
            "first_raw_fourth_change":str(results[0][1])}


def states(n,k):
    if n == 1:
        yield (k,)
    else:
        for j in range(k+1):
            for tail in states(n-1,k-j):
                yield (j,)+tail


def move(x,i,step=1):
    y = list(x)
    y[i] -= 1
    y[(i+step)%len(x)] += 1
    return tuple(y)


def ring(n,k,targets):
    X=list(states(n,k))
    raw={x:prod(q(j) for j in x) for x in X}
    Z=sum(raw.values())
    pi={x:raw[x]/Z for x in X}
    S={x:sum(score(j) for j in x) for x in X}
    mean=sum(pi[x]*S[x] for x in X)
    S={x:S[x]-mean for x in X}
    require(sum(pi[x]*S[x] for x in X)==0, "canonical initial score")
    R={x:sum(g(j) for j in x) for x in X}
    dR={x:sum(dg(j) for j in x) for x in X}
    lr={x:[(i,move(x,i)) for i,j in enumerate(x) if j] for x in X}
    # Matrices are row generators. Compare all oriented entries and
    # their first derivatives with those of the left-going transpose.
    for x in X:
        incoming=Q()
        dincoming=Q()
        for i,c in enumerate(x):
            if not c:
                continue
            y=move(x,i,-1)
            j=(i-1)%n
            require(move(y,j)==x, "reverse transition")
            flux=pi[y]*g(y[j])
            dflux=pi[y]*(S[y]*g(y[j])+dg(y[j]))
            require(flux==pi[x]*g(c), "adjoint")
            require(dflux==pi[x]*(S[x]*g(c)+dg(c)), "adjoint derivative")
            incoming+=flux
            dincoming+=dflux
        require(incoming==pi[x]*R[x], "stationarity")
        require(dincoming==pi[x]*(dR[x]+S[x]*R[x]), "stationarity derivative")

    # Dual-valued application of G or G-J_target (the latter kills
    # on target, keeping its original holding rate).
    def op(vec,kill=None):
        new={}
        for x in X:
            a,b=vec[x]
            w,d=-R[x]*a,-R[x]*b-dR[x]*a
            for i,y in lr[x]:
                if i==kill:
                    continue
                a,b=vec[y]
                w+=g(x[i])*a
                d+=g(x[i])*b+dg(x[i])*a
            new[x]=w,d
        return new

    def passed(vec,target,degree):
        pos=neg=vec
        for _ in range(degree):
            pos=op(pos)
            neg=op(neg,target)
        return {x:tuple((a-b)/factorial(degree) for a,b in zip(pos[x],neg[x])) for x in X}

    def matrix(i,j,d,e):
        one={x:(Q(1),Q(0)) for x in X}
        vec=passed(passed(one,j,e),i,d)
        return (sum(pi[x]*vec[x][0] for x in X),
                sum(pi[x]*(vec[x][1]+S[x]*vec[x][0]) for x in X))

    def paths(i,j,d,e):
        # Expand actual ordered jump paths. In a two-jump window the
        # simplex has volume 1/2. For a single jump the two mean dwell
        # times on the unit simplex are both 1/2.
        tot=[Q() for _ in range(4)]  # mass, initial, jumps, compensator
        for x in X:
            for a,y in lr[x]:
                for b,z in lr[y]:
                    mass=pi[x]*g(x[a])*g(y[b])
                    js=dg(x[a])/g(x[a])+dg(y[b])/g(y[b])
                    if (a,b)==(i,j):
                        hold,comp=Q(1),Q(0)
                        if d+e==3:
                            left,right=(x,y) if d==2 else (y,z)
                            hold=-(R[left]+R[right])/2
                            comp=-(dR[left]+dR[right])/2
                        for h,val in enumerate((hold,hold*S[x],hold*js,comp)):
                            tot[h]+=mass*val
                    if d+e==3:
                        for c,w in lr[z]:
                            ok=(i in (a,b) and c==j) if d==2 else (a==i and j in (b,c))
                            if not ok:
                                continue
                            factor=mass*g(z[c])/2
                            for h,val in enumerate((1,S[x],js+dg(z[c])/g(z[c]),0)):
                                tot[h]+=factor*val
        return tot

    tests=0
    sample=None
    for (i,j),(d,e) in product(targets,((1,1),(2,1),(1,2))):
        ans=matrix(i,j,d,e)
        parts=paths(i,j,d,e)
        require(ans==(parts[0],sum(parts[1:])), "likelihood decomposition")
        if (n,k,i,j,d,e)==(3,1,0,1,1,1):
            require(ans==(Q(1,3),Q(-2,3)), "minimal positive mass")
        if (n,k,i,j,d,e)==(3,3,0,1,2,1):
            require(all(parts), "nonzero compensation test")
            sample=list(map(str,parts))
        tests+=1
    return len(X),tests,sample


def rings():
    count=tests=0
    witness=None
    for n,limit,targets in [(3,6,[(0,1),(1,0)]),(4,4,[(0,2)])]:
        for k in range(limit+1):
            size,num,sample=ring(n,k,targets)
            count+=size
            tests+=num
            if sample:
                witness=sample
    return {"states":count,"threshold_coefficients":tests,
            "three_sites_mass_three_order_2_1":witness}


def inversions(word):
    # red=1, blue=0
    return sum(a>b for i,a in enumerate(word) for b in word[i+1:])


def colours():
    rate=Q(2,3)
    words=updates=checks=0
    for length in range(1,10):
        for a in range(length+1):
            b=length-a
            weight=mean=last=Q()
            for places in combinations(range(length),a):
                row=tuple(int(i in places) for i in range(length))
                inv=inversions(row)
                w=rate**inv
                weight+=w
                mean+=w*inv
                last+=w*row[-1]
                for k in range(length+1):
                    red=sum(row[:k])
                    blue=length-k-sum(row[k:])
                    require(min(red,blue)<=red*blue<=inv,"cut inversion bound")
                words+=1
            norm=prod((1-rate**(b+i))/(1-rate**i) for i in range(1,a+1))
            require(norm==weight,"q binomial")
            require(last/weight==(1-rate**a)/(1-rate**length),"resampling law")
            require(mean/weight<=sum(i*rate**i/(1-rate**i) for i in range(1,a+1)),
                    "mean inversion count")
            for low in range(5):
                for G in [g,lambda k: int(k>0),lambda k: 1-rate**k,
                          lambda k: 1-rate**min(k,4)]:
                    denom=G(low+length)-G(low)
                    if denom:
                        p=Q(G(low+a)-G(low))/denom
                        require(p>=last/weight,"geometric comparison")
                        checks+=1
    # A,B are true and reference red counts inside the departing block.
    # gap is the reference prefix excess just before that block.
    for m in range(1,9):
        for A,B,gap in product(range(m+1),range(m+1),range(m+2)):
            newgap=gap+B-A
            if newgap<0:
                continue
            p=(1-Q(1,2)**A)/(1-Q(1,2)**m)
            s=(1-rate**B)/(1-rate**m)
            cuts=sorted({Q(0),p,s,Q(1)})
            for l,u in zip(cuts,cuts[1:]):
                coin=(l+u)/2
                require(newgap+int(coin<p)-int(coin<s)>=0,"coupled prefix update")
                updates+=1
    # A single marked clock (threshold 2) makes a genuine max defect.
    U=(0,2)
    V=(1,1)
    def step(h):
        return h[1]-int(h[1]-h[0]>=2)
    require(step(tuple(map(max,U,V)))-max(step(U),step(V))==1,
            "one-jump maximum defect")
    return {"words":words, "rate_comparisons":checks, "coupled_updates":updates}


def blocks():
    # Condition on a total, leaving q weights unnormalised. The affine
    # subtraction used here is arbitrary since these identities are exact
    # even before choosing the tangent to the stationary current.
    def local(k):
        return g(k)-1-Q(1,7)*(k-2)
    @lru_cache(None)
    def coeff(m,k):
        if k<0:
            return Q(0)
        if m==1:
            return q(k)
        return sum(q(j)*coeff(m-1,k-j) for j in range(k+1))
    def R(m,k):
        return m*(coeff(m,k-1)/coeff(m,k)-1-Q(1,7)*(Q(k,m)-2))
    # Conditional sums for two neighbouring totals can be coupled by
    # changing the first occupation by 0 or 1, never by a larger amount.
    ordered=0
    for m in range(2,10):
        for k in range(13):
            low=[q(j)*coeff(m-1,k-j)/coeff(m,k) for j in range(k+1)]
            high=[q(j)*coeff(m-1,k+1-j)/coeff(m,k+1) for j in range(k+2)]
            for cut in range(k+1):
                require(sum(low[:cut])<=sum(high[:cut+1])<=sum(low[:cut+1]),
                        "ordered bridge quantiles")
                ordered+=1
            if m==2:
                require(sum(i*a for i,a in enumerate(low))==Q(k,2),
                        "heat-bath midpoint")
                for h in range(1,k+1):
                    require(sum(low[:h])*sum(low[h:])<=(k+1)*low[h],
                            "single edge Poincare congestion")
    families=bridges=quantiles=0
    for m in [1,2,3,4]:
        for k in range(8):
            denom=coeff(2*m,k)
            p=[coeff(m,i)*coeff(m,k-i)/denom for i in range(k+1)]
            require(sum(p)==1 and p==p[::-1],"split normalization")
            require(all(p[i]**2>=p[i-1]*p[i+1] for i in range(1,k)),
                    "split log concavity")
            H=[2*R(m,i)-R(m,k-i)-Q(1,2)*R(2*m,k) for i in range(k+1)]
            require(sum(x*y for x,y in zip(p,H))==0,"conditional centering")
            # Check against the full canonical fibre with nonconstant weights.
            score_sum=Q(0)
            for x in states(2*m,k):
                weight=prod(q(j) for j in x)
                score_sum+=weight*sum((i+1)*local(j) for i,j in enumerate(x))
                bridges+=1
            require(score_sum==denom*Q(2*m+1,2)*R(2*m,k),"projection")
            for xi in (Q(1,40),Q(1,3),Q(1,2)):
                scale=max([Q(1)]+list(map(abs,H)))
                alt=[a*(1+xi*h/scale) for a,h in zip(p,H)]
                require(sum(alt)==1 and min(alt)>0,"positive tilt")
                # Enumerate every pair of support points of the common
                # quantile coupling and check the hazard displacement bound.
                F=G=Q()
                i=j=0
                while i<=k and j<=k:
                    edge,edge2=F+p[i],G+alt[j]
                    if max(F,G)<min(edge,edge2):
                        require(abs(i-j)<=3+4*xi/max(p),"split displacement")
                        quantiles+=1
                    if edge<=edge2:
                        F=edge
                        i+=1
                    if edge2<=edge:
                        G=edge2
                        j+=1
            families+=1
    # Exact derivative of a product tilt on four independent two-site
    # splits. Use a nonlinear observable of all four bridge heights.
    supports=[]
    for k in [1,2,3,4]:
        supports.append([(i,q(i)*q(k-i)/coeff(2,k),2*i-k) for i in range(k+1)])
    deriv=Q()
    vals=[Q() for _ in range(5)]
    for row in product(*supports):
        W=max(x[0] for x in row)**2
        mass=prod(x[1] for x in row)
        deriv+=W*mass*sum(x[2] for x in row)
        for j in range(5):
            vals[j]+=W*mass*prod(1+Q(j,32)*x[2] for x in row)
    require(deriv==32*sum(a*b for a,b in zip(vals,stencil(4))),
            "simultaneous perturbation")
    return {"split_laws":families,"bridge_states":bridges,
            "coupled_quantiles":quantiles, "ordered_bridge_cuts":ordered,
            "product_response":str(deriv)}


def stencil(m):
    rest=[Q((-1)**(i-1)*comb(m,i),i) for i in range(1,m+1)]
    return [-sum(rest)]+rest


def exponents():
    c=stencil(40)
    for degree in range(41):
        require(sum(a*i**degree for i,a in enumerate(c))==int(degree==1),
                "finite-difference polynomial identity")
    # K=N/l, l=N^alpha at crossover. All decay tests are strict.
    alpha=Q(1,10)
    small=Q(1,2)+Q(3,2)*alpha-Q(3,4)+Q(1,40)
    rounding=-Q(1,2)+(1-alpha)*Q(21,40)
    remainder=Q(21,40)+41*(Q(1,2)-Q(21,40))
    transport=Q(1,8)-Q(1,2)
    require((small,rounding,remainder,transport)==
            (Q(-3,40),Q(-11,400),Q(-1,2),Q(-3,8)),"block exponents")
    m,gamma,p=Q(23,8),Q(1,8),Q(21,4)
    tail=2+(2-gamma)*(m-1)
    require(5<p<tail and 1<m<3 and 0<gamma<1,"continuity budget")
    for k in range(50):
        require(sum(max(k-abs(i),0) for i in range(-k,k+1))==k*k,
                "integrated covariance")
    # Choose rational chi, c so that lambda follows from c^3.
    for chi,c0 in product([Q(1,7),Q(5,2),Q(17,3)],[Q(1,2),Q(1),Q(4,3)]):
        lam=2*c0**3/chi**2
        b=2*c0**2/chi
        require(chi*b/c0**2==2 and lam*c0/(2*b*b)==Q(1,4),"KPZ units")
        require(4*b**3/(lam**2*chi)==8,"squared time conversion")
    return {"stencil_degree":40,"rounding_power":str(rounding),
            "example_tail_exponent":str(tail),"grid_moment":str(p)}


def crossing_profiles():
    # Four cuts, three possible changes of side. Ties are permitted.
    profiles=[p for p in product(range(4),repeat=4) if list(p)==sorted(p)]
    total=eligible=mixed=prefix_checks=0
    witness=None
    for U,V,m in product(profiles,profiles,range(3)):
        total+=1
        if any(u<v if i<=m else u>v for i,(u,v) in enumerate(zip(U,V))):
            continue
        eligible+=1
        top=tuple(map(max,U,V))
        red=[max(top[k]-U[k] for k in range(i+1)) for i in range(4)]
        blue=[max(top[k]-V[k] for k in range(i,4)) for i in range(4)]
        require(red[m]==blue[m+1]==0,"support at the cut")
        word=[]
        for i in range(1,4):
            nr=red[i]-red[i-1]
            nb=blue[i-1]-blue[i]
            require(0<=nr<=top[i]-top[i-1] and nb>=0,"ordered occupations")
            if nr*nb:
                require(i==m+1,"mixed crossing site only")
                mixed+=1
                witness=(U,V,m,nr,nb)
            word.extend([0]*nb+[1]*nr)
            require(sum(word)==red[i]==max(len(word)-blue[0],0),
                    "minimal prefix at site boundary")
            require(blue[i]==blue[0]+sum(word)-len(word),"blue suffix")
            prefix_checks+=1
        require(word==sorted(word),"blue before red")
    require((total,eligible,mixed)==(3675,882,94) and witness,"mixed regression")
    return dict(tested=total,crossing=eligible,mixed=mixed,site_checks=prefix_checks)


def cuts_and_tails():
    # Ordered partitions into intervals. -infinity = None (a reservoir boundary).
    # Schedules have exactly three site choices, with state-dependent acceptance.
    def step(H,i,threshold):
        if H[i] is None:
            return H
        prev=H[i-1] if i else None
        if prev is None or H[i]-prev>=threshold:
            return H[:i]+(H[i]-1,)+H[i+1:]
        return H
    def join(A,B):
        return tuple(b if a is None else a if b is None else max(a,b)
                     for a,b in zip(A,B))
    def restrict(H,a,b):
        return tuple(None if i<a else H[min(i,b)] for i in range(len(H)))
    profiles=[p for p in product(range(4),repeat=4) if list(p)==sorted(p)]
    # P(threshold=1,2,3)=(4,2,1)/7. The ratio bound is 1/2.
    # Test the actual two-piece tail against the exact finite partition sum
    # of the inversion law when both heights are clipped to -6.
    tested=defects=nonnull=zero=0
    for H,m in product(profiles,range(3)):
        L=restrict(H,0,m)
        R=restrict(H,m+1,3)
        require(join(L,R)==H,"interval join")
        lo=tuple(-6 if x is None else x for x in R)
        a=H[-1]-H[m]
        b=H[m]+6
        weights={}
        for inds in combinations(range(a+b),a):
            word=tuple(int(i in inds) for i in range(a+b))
            inv=inversions(word)
            weights[inv]=weights.get(inv,0)+Q(1,2**inv)
        for u in [1,2,3]:
            require(sum(w for k,w in weights.items() if k>=u*u) <=
                    Q(2,3)**(u*u)*sum(w*Q(3,2)**k for k,w in weights.items()),
                    "exponential moment tail with q'=3/4")
        for sched in product(range(4),repeat=3):
            cloud={(H,L,R,lo):1}
            for i in sched:
                nxt={}
                for paths,count in cloud.items():
                    for threshold,weight in [(1,4),(2,2),(3,1)]:
                        new=tuple(step(X,i,threshold) for X in paths)
                        nxt[new]=nxt.get(new,0)+count*weight
                cloud=nxt
            require(sum(cloud.values())==343,"clock mass")
            for (full,left,right,clipped),count in cloud.items():
                lower=join(left,right)
                require(join(left,clipped)==lower,"reservoir limit")
                require(all(i>=j for i,j in zip(full,lower)),"max contraction order")
                defects+=int(full!=lower)
                nonnull+=1
            for i in range(4):
                for u in [1,2]:
                    mass=sum(count for (f,l,r,_),count in cloud.items()
                             if f[i]-join(l,r)[i]>=u)
                    bound=sum(w for k,w in weights.items() if k>=u*u)
                    require(mass*sum(weights.values())<=343*bound,
                            "finite cut tail at prescribed clock sites")
                    tested+=1
                    zero+=int(mass==0)
    require(0<zero<tested and defects>0,"nontrivial cut errors")
    return dict(scheduled_tails=tested,nonzero_tails=tested-zero,
                histories_after_merging=nonnull,defects=defects)


def fourier_burgers():
    # Project d_x(u^2) onto cos x, sin x, cos 2x, sin 2x in equal
    # coordinates a,b,c,d. Apply the resulting vector field to probabilists'
    # Hermites (x H_j = H_{j+1}+ j H_{j-1}). Check skewness independently
    # from the expected squared norm of each tensor Hermite.
    flow=[[(1,0,3),(-1,1,2)],[(-1,0,2),(-1,1,3)],
          [(2,0,1)],[(-1,0,0),(1,1,1)]]
    def shift(t,i,b):
        return t[:i]+(t[i]+b,)+t[i+1:]
    def mul(t,i):
        yield shift(t,i,1),1
        if t[i]:
            yield shift(t,i,-1),t[i]
    @lru_cache(None)
    def gen(t):
        v={}
        for i,j in enumerate(t):
            if j:
                for c,a,b in flow[i]:
                    for s,x in mul(shift(t,i,-1),a):
                        for r,y in mul(s,b):
                            v[r]=v.get(r,0)+j*x*y*c
        return {k:u for k,u in v.items() if u}
    def sq(t):
        return prod(factorial(i) for i in t)
    count=entries=0
    for k in range(9):
        for t in states(4,k):
            count+=1
            for r,z in gen(t).items():
                require(abs(sum(r)-k)==1,"only neighbouring chaoses")
                require(z*sq(r)==-gen(r).get(t,0)*sq(t),"Burgers skewness")
                entries+=1
    require(gen((0,0,0,1))=={(2,0,0,0):-1,(0,2,0,0):1},"mode-two sign")
    for m in range(1,160):
        p=2*(1+Q(1,4*m))
        require(Q(1,2)-1/p==Q(1,8*m+2),"trace gain")
    # The Wick multiplier smoothing estimate uses the probability of exactly
    # one failure. No frequency cutoff on the chaos index is being tested.
    sets=0
    for vec in product([Q(0),Q(2,5),Q(4,5),Q(1)],repeat=6):
        require(sum((1-v)*prod(vec[:i]+vec[i+1:]) for i,v in enumerate(vec))<=1,
                "multiplier inequality")
        sets+=1
    return dict(hermites=count,nonzero_entries=entries,multiplier_arrays=sets)


def slab_checks():
    # Exact mean in the stationary geometric example j(d)=d/(1+d).
    rho=Q(1)
    v,lam=Q(1,4),Q(1,4)
    B=Q(9,16)
    alpha=1/(16*lam)
    require(Q(1,2)<B<Q(5,8) and Q(5,8)**3<Q(1,4),
            "old radius contains auxiliary pin")
    require(alpha*(Q(1,2)+lam*alpha/4-B)==-3*alpha/64,"final comparison")
    tests=0
    for S,K in product([3,8,13,31],[4096,8192,65536]):
        h=S*K  # t^(1/3)
        def mean(theta,x,u):
            d=rho+theta/h
            require(d>0,"trial density")
            return theta*x+u*h*h*(Q(1,2)+v*(d-rho)-d/(1+d))
        for side in [-1,0,1]:
            th=-side*S/lam
            for drift in [-1,1]:
                aux=th+drift*alpha*S
                pay=alpha*B*S*S
                start=drift*Q(5,8)*S
                require(mean(aux,start,0)-pay-mean(th,start,0)>=alpha*S*S/16,
                        "initial exterior dominance")
                for x in [Q(0),Q(side*S,2),Q(side*S)]:
                    for u in ([Q(0),Q(1,4),Q(1,2)] if not side else [Q(1,2)]):
                        gap=mean(aux,x,u)-mean(th,x,u)-pay
                        require(gap<=-alpha*S*S/32,"end exterior separation")
                        tests+=1
    # Curved traces: exact tangent and normalized barrier identities.
    annuli=0
    for T in [Q(1,2),Q(1),Q(5,2)]:
        beta=Q(3,4)/T
        eta=Q(1,4)
        sig=1/T-beta-eta**2/T
        for R,k in product([4,22,1000],range(17)):
            x=R*(1+eta*k/16)
            theta=2*R/T
            gap=theta*x-R*R/T-sig*R*R/4-beta*x*x
            require(gap>=3*sig*R*R/4,"quadratic annulus")
            require(-R*R/T+T*theta**2/4==0,"tangent normalization")
            annuli+=1
    require(2*Q(4,5)**3>1,"geometric loss summability majorant")
    return dict(geometric_flux_tests=tests,annulus_tests=annuli)


def label_departure():
    # Check when a tag is in the departing block, including site 0 ties.
    bound=Q(3,4)
    rules=[g,lambda k: 1-bound**min(4,k),lambda k: Q(k>0)]
    tags=comp=0
    for G,l,m in product(rules,range(6),range(1,10)):
        denom=G(l+m)-G(l)
        if not denom:
            continue
        send_y=(G(l+m)-G(l+m-1))/denom
        send_z=(G(l+1)-G(l))/denom
        require(0<=send_y<=send_z<=1,"departure ordering")
        require(G(l)+denom*(1-send_y)==G(l+m-1),"removed tag rate")
        require(G(l)+denom*send_z==G(l+1),"added tag rate")
        for a in range(-10,11):
            b=a+m-1
            mass_y=sum(bound**i for i in range(a,b+1) if i>=0)
            mass_z=sum(bound**(-i) for i in range(a,b+1) if i<=0)
            if mass_y:
                require(send_y*mass_y<=bound**b,"positive geometric tag")
                comp+=1
            if mass_z:
                require(send_z*mass_z>=(bound**(-b) if b<=0 else 0),
                        "negative geometric tag")
                comp+=1
            cuts=sorted({Q(0),Q(1),send_y,send_z})
            for left,right in zip(cuts,cuts[1:]):
                coin=(left+right)/2
                require(a<=(b if coin<send_y else a)<=(b if coin<send_z else b-1)<=b,
                        "tag positions when starting at a common site")
                tags+=1
    return dict(tags=tags,geometric_comparisons=comp)


def nongeometric_rate():
    # g(k)=k/(k+1), with c0=C0=p=1 in (36). The power comparison
    # below includes blocks much larger than the middle occupation.
    def r(k):
        return Q(k,k+1)
    def d(k):
        return r(k)-r(k-1)
    for k in range(1,201):
        require(1-d(k+1)/d(k)==Q(2,k+2) and (1-r(k-1))/d(k)==k+1,
                "nongeometric increment tail")
    local=large=reservoir=0
    for M in range(1,9):
        B=M+2
        D=4*M*B
        w=1-min(Q(1,1+M+D),Q(1,2*D))
        require(w**(D-1)>=Q(1,2),"comparison at cutoff")
        powers=[w**j for j in range(D+2)]
        for l in range(M+1):
            for a in range(1,M-l+1):
                for m in range(a,D+2):
                    lhs=(r(l+a)-r(l))/(r(l+m)-r(l))
                    require(lhs*(1-powers[m])>=1-powers[a],"local word comparison")
                    if m<=D:
                        local+=1
                    else:
                        large+=1
                # All m>D are bounded by the same two monotone bounds
                # for the real and the reference send probabilities.
                require((r(l+a)-r(l))/(1-r(l))>=Q(1,B)>
                        (1-powers[a])/(1-powers[D]),"unbounded outer occupation")
                reservoir+=1
    # A fixed q fails far enough in the untruncated rate, and positive
    # equal increments fail already at the very first two particles.
    for j in range(2,50):
        w=1-Q(1,j)
        l=4*j
        require(d(l+1)/(d(l+1)+d(l+2))<1/(1+w),"fixed-q obstruction")
        require(Q(1,2)<1/(1+w),"positive linear stretch")
    return dict(local=local,larger=large,reservoir_bounds=reservoir)


def one_sided():
    # The positive height increase of C-W on any interval cannot grow.
    walks=[p for p in product(range(5),repeat=4) if list(p)==sorted(p)]
    def rise(h,g):
        v=[a-b for a,b in zip(h,g)]
        return max(v[j]-v[i] for j in range(4) for i in range(j+1))
    def step(x,i,h):
        return x[:i]+(x[i]-int(x[i]-x[i-1]>=h),)+x[i+1:]
    comparisons=0
    for C,W in product(walks,repeat=2):
        before=rise(C,W)
        for i,h in product(range(1,4),range(1,5)):
            require(rise(step(C,i,h),step(W,i,h))<=before,"one-sided oscillation")
            comparisons+=1
    # Product-order inequality in a finite conditional exterior. X is a
    # minimum-response analogue, Y a polymer density at a fixed central site.
    cases=0
    for n in range(1,6):
        for interior in range(1,6):
            pairs=[]
            for v in product([Q(1,2),Q(2)],repeat=n):
                up=[prod(v[:i]) for i in range(1,n+1)]
                X=Q(1)/(interior+sum(1/i for i in up))
                Y=Q(1)/(interior+sum(up))
                pairs.append((X,Y))
            require(len(pairs)*sum(x*y for x,y in pairs) <=
                    sum(x for x,y in pairs)*sum(y for x,y in pairs),
                    "opposite exterior covariance")
            cases+=1
    return dict(oscillation_checks=comparisons,conditional_products=cases)


def ratio_at_last_red():
    # Section 15.4. The very small losses at large odd indices need not
    # control a comparison made at a small middle occupation.
    from math import isqrt

    def d(k):
        j = (k+1)//2
        weight = Q(1, 4**(j-1))
        loss = Q(1, 2**(1+isqrt(2*j-1)))
        return weight if k % 2 else weight*(1-loss)

    total = 0
    examples = 0
    for M in range(1,10):
        gamma = min(1-d(k+1)/d(k) for k in range(1,M+1))
        require(gamma == Q(1, 2**(1+isqrt(2*((M+1)//2)-1))), "pair losses")
        D = 12*M  # B_M <= 3
        w = 1-gamma/(2*D)
        rates = [Q(0)]
        for k in range(1, D+M+2):
            rates.append(rates[-1]+d(k))
        powers = [w**i for i in range(D+2)]
        require(powers[D-1]>=1-gamma/2, "last-red ratio bound")
        for l in range(M):
            for a in range(1,M-l+1):
                A = rates[l+a]-rates[l]
                for m in range(a+1,D+2):
                    B = rates[l+m]-rates[l+a]
                    require(A*(powers[a]-powers[m])>=B*(1-powers[a]), "red send")
                    if m<=D:
                        require(B*a<=(1-gamma)*(m-a)*A, "last-red loss alone")
                    total+=1
                    examples+=int(d(l+m)/d(l+m-1)>w)
    require(examples>0, "a block beyond the local ratio bound was exercised")
    return dict(comparisons=total, weaker_later_ratio=examples)


def bounded_slope_majorant():
    # A finite regression for the last step of Section 15.3. Include missing
    # left cuts. All right slopes, including jumps larger than D, are allowed.
    from itertools import combinations_with_replacement
    count = jumps = affine = 0
    for data in combinations_with_replacement(range(-1,8),6):
        if data[-1] < 0:
            continue
        for D in (1,2,3):
            h=[max(data[j]-D*(j-i) for j in range(i,6) if data[j]>=0)
               for i in range(6)]
            require(all(data[i]<0 or data[i]<=h[i] for i in range(6)), "domination")
            require(all(0<=h[i+1]-h[i]<=D for i in range(5)), "bounded increments")
            require(h[-1]==data[-1], "terminal cut")
            for i in range(5):
                val=h[i+1]-D
                require(h[i]==(val if data[i]<0 else max(data[i],val)),
                        "minimum slope-constrained majorant")
                jumps+=int(data[i]>=0 and h[i]>data[i])
            for slope in (0,1,D):
                cap=max(x-slope*j for j,x in enumerate(data) if x>=0)
                require(all(h[j]<=cap+slope*j for j in range(6)), "affine cap")
                affine+=1
            count+=1
    require(jumps>0, "nontrivial regularizations")
    return dict(profiles=count, strict_lifts=jumps, affine_caps=affine)


# B: retained finite tests of concentration and first-order cancellation.
def smooth_exchange():
    # Two independent tests. The early source loss cannot be paid twice by
    # crossing two rising intervals. Vary ordered choices of the jump times.
    grid = list(range(-1,15))
    tips = (1,4,7,10)
    def phi(i,x):
        return i*max(0,min(1,x-tips[i-1]+1))-2*i*max(0,min(x,13)-tips[i-1])
    paths = 0
    for i in range(1,5):
        for path in combinations_with_replacement(grid,i):
            p = path[::-1]
            val = phi(i,p[-1])+sum(phi(j,p[j-1])-phi(j,p[j]) for j in range(1,i))
            require(val<=i, "maximum queue shift")
            if abs(p[0]-tips[i-1])>1 or p[-1]<=tips[i-1]-1:
                require(val<=i-1,"exterior loss")
            paths += 1
    # An outside variable y determines the common linear expansion point.
    # On the exceptional branch the couplings have the same marginals.
    f = lambda a,b: a*a+3*a*b+2*b*b+5*a-7*b
    ntest = 0
    for a,b in product(range(-2,3), repeat=2):
        for h in (Q(1,3), Q(1,8), Q(1,19)):
            cost = sum(f(a+e*h,b+e*h)-f(a+e*h,b-e*h) for e in (-1,1))/2
            require(cost==6*h*h, "conditional linear cancellation")
            ntest += 1
    # Additive thresholds cannot represent an arbitrary 2x2 array.
    require(all((a+c)+(b+d)==(a+d)+(b+c)
                for a,b,c,d in product(range(-3,4),repeat=4)), "additive thresholds")
    require(0+1 != 0+0, "threshold witness")
    pexp = Q(7,8)
    branch = 4*pexp/3-Q(2,3)
    pair = 2*(2*pexp/3)-Q(2,3)
    require(branch==pair==Q(1,2),"outside bad probability")
    require(branch+Q(1,3)<1<branch+Q(2,3)==Q(7,6),"replacement exponent")
    require(Q(7,12)-Q(1,2)==Q(2,3)-Q(7,12)==Q(1,12),"rank margins")
    return dict(queue_paths=paths, smooth_couplings=ntest, summed_gain="1/6")



# Sections 1-10. Rational arithmetic throughout.
from itertools import accumulate, combinations_with_replacement


def exclusion_crossings():
    def path(eta, pin=0):
        return (pin,) + tuple(accumulate(eta, initial=pin))[1:]

    def steps(h):
        return tuple(b-a for a,b in zip(h, h[1:]))

    def valid(h):
        return all(x in (0,1) for x in steps(h))

    def norm(h,t):
        return max(abs(x-y) for x,y in zip(h,t))

    def repair(u,v,k):
        c = tuple(map(max,u,v))
        r = tuple(c[i] if i<=k else max(u[i],c[k]) for i in range(len(c)))
        b = tuple(c[i] if i>k else max(v[i],c[k+1]-(k+1-i)) for i in range(len(c)))
        return c,r,b

    samples = repaired = exact = 0
    for u0,v0 in product(product((0,1),repeat=5),repeat=2):
        for shift in (-1,0,1):
            u,v=path(u0),path(v0,shift)
            for k in range(5):
                err=max([0]+[v[j]-u[j] if j<=k else u[j]-v[j] for j in range(6)])
                c,r,b=repair(u,v,k)
                require(valid(r) and valid(b) and tuple(map(max,r,b))==c,
                        "unit-slope crossing repair")
                require(max(norm(r,u),norm(b,v))<=err,"repair cost")
                repaired+=int(err>0)
                if not err:
                    exact+=1
                    rr=tuple(max(c[j]-u[j] for j in range(i+1)) for i in range(6))
                    bb=tuple(max(c[j]-v[j] for j in range(i,6)) for i in range(6))
                    up=tuple(x-y for x,y in zip(c,rr))
                    vp=tuple(x-y for x,y in zip(c,bb))
                    require(valid(up) and valid(vp),"reduced paths")
                    require(all(x<=y<=z for x,y,z in zip(steps(up),steps(c),steps(vp))),
                            "ordered projected occupations")
                    word=[int(y>x) for x,y,z in zip(steps(up),steps(c),steps(vp)) if z>x]
                    require(inversions(word)==0,"sorted colors")
                    require(all(min(x,y)==0 for x,y in zip(rr,bb)),"no initial defect")
                samples+=1
    return dict(samples=samples,exact=exact,nonzero_tolerance=repaired)


def conditional_colours():
    # A, R, B and vacancy in increasing priority number.
    bonds=prefix=balance=profile=0
    for x,y in product(range(4),repeat=2):
        for sign in (-1,1):
            a,b=(y,x) if sign*(y-x)>0 else (x,y)
            for threshold in range(3):
                pair=int(x<=threshold),int(y<=threshold)
                result=pair[::-1] if sign*(pair[0]-pair[1])>0 else pair
                require(result==(int(a<=threshold),int(b<=threshold)),"projected arrow")
                bonds+=1
            if {x,y}=={1,2}:
                require(((a,b)==(1,2))==(sign<0),"biased color arrow")

    for size in range(2,10):
        for word in product((0,1),repeat=size):
            inv=inversions(word)
            for j in range(size+1):
                r,l=sum(word[:j]),len(word[j:])-sum(word[j:])
                require(inv>=r*l and r*l>=min(r,l)**2,"prefix inversion cost")
                prefix+=1
            for j in range(size-1):
                if word[j:j+2]!=(1,0):
                    continue
                swapped=word[:j]+(0,1)+word[j+2:]
                for w in (Q(1,3),Q(1),Q(59),Q(10000)):
                    z=w/(1+w)
                    require(z**inv*(1+w)==z**inversions(swapped)*w,"edge balance")
                    balance+=1
    # Exhaust the two-copy update of a binary word on an ordered rank pair.
    for size in range(2,7):
        for x,y in product(product((0,1),repeat=size),repeat=2):
            if sum(x)!=sum(y) or any(a>b for a,b in zip(accumulate(x),accumulate(y))):
                continue
            for j,rev in product(range(size-1),(True,False)):
                def update(u):
                    return u[:j]+tuple(sorted(u[j:j+2],reverse=rev))+u[j+2:]
                require(all(a<=b for a,b in zip(accumulate(update(x)),accumulate(update(y)))),
                        "prefix order survives a clock")
                profile+=1
    return dict(projected_bonds=bonds,rank_couplings=profile,prefixes=prefix,
                detailed_balance=balance)


def exclusion_generator():
    local=pairs=expansions=0
    for rho in (Q(1,7),Q(1,3),Q(1,2),Q(7,8)):
        chi=rho*(1-rho)
        for w in (Q(0),Q(1,7),Q(1),Q(12345)):
            p=w+1
            for x,y in product((0,1),repeat=2):
                rate=p*x*(1-y)-w*y*(1-x)
                xx,yy=x-rho,y-rho
                require(rate==chi+(1-2*rho)*xx+(w+rho)*(xx-yy)-xx*yy,
                        "signed current expansion")
                if w:
                    e=p/w
                    left=p*x*(1-y)*(1/e-1)+w*y*(1-x)*(e-1)
                    require(left==-x+y==p*e**(-x)+w*e**y-p-w,"linear drift")
                local+=1
        # Series division in inverse temperature. Denominator is exp(b)-1.
        def series_ratio(f,m):
            ans=[]
            for k in range(m+1):
                r=f(k+1)-sum(ans[j]/factorial(k+1-j) for j in range(k))
                ans.append(r)
            return ans
        vel=series_ratio(lambda j:((1-rho)**j-rho**j)/factorial(j),4)
        ratio=series_ratio(lambda j:((1-rho)**j+rho**j-1)/factorial(j),4)
        require(vel[0]==1-2*rho and vel[1]==vel[3]==0, "speed variance scaling")
        require(ratio==[0,-chi,0,chi**2/12,0],"centered heat residual")
        expansions+=1

        for r in (2,4,6,8,10,12):
            # Unnormalized sums of integer centered products before averaging.
            tot=[0]*(r+1)
            sub=[0]*(r+1)
            den,num=rho.denominator,rho.numerator
            weights=list(range(1,r+1,2))
            for eta in product((0,1),repeat=r):
                k=sum(eta)
                xx=[x*den-num for x in eta]
                currents=[-2*x*y for x,y in zip(xx[::2],xx[1::2])]
                tot[k]+=sum(currents)
                sub[k]+=sum(a*x for a,x in zip(weights,currents))
                pairs+=1
            for k in range(r+1):
                t=k-r*rho
                value=-(t*t-r*chi-(1-2*rho)*t)/(r-1)
                require(Q(tot[k],comb(r,k)*den**2)==value,"two-site projection")
                require(Q(sub[k],comb(r,k)*den**2)==value*sum(weights)/len(weights),
                        "weighted pair projection")
    return dict(local=local,pair_words=pairs,exact_expansions=expansions)


def rational_solve(mat,rhs):
    mat=[list(map(Q,row))+[Q(b)] for row,b in zip(mat,rhs)]
    n=len(mat)
    for j in range(n):
        k=next(k for k in range(j,n) if mat[k][j])
        mat[j],mat[k]=mat[k],mat[j]
        val=mat[j][j]
        mat[j]=[x/val for x in mat[j]]
        for i in range(n):
            if i!=j and mat[i][j]:
                scale=mat[i][j]
                mat[i]=[x-scale*y for x,y in zip(mat[i],mat[j])]
    return [row[-1] for row in mat]


def finite_resolvent():
    # Finite-circle analogue of (26) at theta=pi/2 with rational imaginary shift.
    # This tests the operator bound itself at general frequency offsets.
    solved=strict=symbols=0
    for length,particles in ((4,1),(4,2),(4,3),(8,2)):
        configs=[x for x in product((0,1),repeat=length) if sum(x)==particles]
        n=len(configs)
        idx={v:i for i,v in enumerate(configs)}
        first=[sum(x[i]*(1,0,-1,0)[i%4] for i in range(length)) for x in configs]
        second=[sum(x[i]*(0,1,0,-1)[i%4] for i in range(length)) for x in configs]
        f=first+second
        for w in (Q(0),Q(2,3),Q(101)):
            G=[[Q(0) for j in range(n)] for i in range(n)]
            for i,x in enumerate(configs):
                for s in range(length):
                    j=(s+1)%length
                    if x[s]==x[j]:
                        continue
                    y=list(x)
                    y[s],y[j]=y[j],y[s]
                    r=w+x[s]
                    G[i][idx[tuple(y)]]+=r
                    G[i][i]-=r
            for i in range(n):
                require(sum(G[i])==sum(row[i] for row in G)==0,"stationary ring")
                for vec in (first,second):
                    require(sum((G[i][j]+G[j][i])*vec[j] for j in range(n))/2
                            ==-(2*w+1)*vec[i],"heat symbol")
                    symbols+=1
            for pole,offset in ((Q(1),Q(0)),(Q(2,3),Q(3,7))):
                m=[[Q(0) for _ in range(2*n)] for _ in range(2*n)]
                for i in range(2*n):
                    for j in range(n):
                        m[i][j+(i//n)*n]=-G[i%n][j]
                    m[i][i]+=pole
                    m[i][(i+n)%(2*n)]=offset if i>=n else -offset
                u=rational_solve(m,f)
                require(all(sum(x*z for x,z in zip(row,u))==b for row,b in zip(m,f)),
                        "resolvent equation")
                actual=sum(x*y for x,y in zip(f,u))
                cap=sum(x*x for x in f)/(pole+2*w+1)
                require(0<actual<=cap,"skew resolvent comparison")
                solved+=1
                strict+=int(actual<cap)
    require(0<strict<solved,"sharp and strict cases")
    return dict(heat_modes=symbols,systems=solved,strict=strict)


def slab_and_mesh():
    kappa=Q(1,24)
    alpha=Q(1,16)
    # Cost of the stationary field union, geometric series and base scales.
    decay=kappa*(Q(3,2)*64-1)-Q(5,3)
    cost=Q(1,3)-2*kappa
    base=3*kappa/(1+3*kappa)
    require(decay==Q(55,24)>0 and cost==Q(1,4) and base==Q(1,9),
            "space-time union and single-cut base")
    require(7*kappa<Q(2,3) and 7*kappa-Q(8,3)<-1,"interval base radius")
    require(2*kappa+Q(1,4)*base==base>Q(1,12),"join reliability")
    require(Q(9,16)**3<Q(1,4),"old radius")
    require(Q(1,2)+Q(1,64)-Q(9,16)==-Q(3,64),"tilt margin")
    require(1+Q(1,32)<2<4,"initial interval comparison")
    p=512
    require((Q(1,4)-alpha)*p/4>5,"initial source union")
    require(Q(5,2)+Q(9,2)+3==10 and Q(p,8)>10,"template count")
    require(1+alpha<3 and alpha<Q(1,8),"exponential buffer")
    durations=0
    for block in (1,2,3,8,11,22,39,83,257):
        for start in range(-7*block,7*block+1):
            b=(start//block+2)*block
            bn=(start//(2*block)+2)*(2*block)
            d=b-start
            dd=bn-start
            require(block<=d<=2*block and 2*block<=dd<=4*block,
                    "dyadic age")
            require(bn-b in (block,2*block) and 3*d<=2*dd<=6*d,
                    "duration ratio")
            durations+=1
    # A two-step moment upgrade iteration, checking strict integrability ranges.
    level=Q(2)
    steps=0
    while level<64:
        disp=level*Q(4,3)
        nxt=level*Q(5,2)
        require(disp<level*Q(3,2) and nxt<2+(2-Q(1,20))*(disp-1),"strict gain")
        level=nxt
        steps+=1
    return dict(duration_tests=durations,dyadic_gain=str(decay),
                upper_height_power=str(cost),base_power=str(base),
                bootstrap_iterations=steps,initial_union_spare=str((Q(1,4)-alpha)*p/4-5))


def lattice_envelopes():
    # Logarithms in units of one exponential jump. Check arbitrary rounding
    # phases and sharp least extensions, including holes in the lower support.
    def floor(z):
        return z.numerator//z.denominator

    def ceil(z):
        return -floor(-z)

    def extension(samples):
        return [max(h+min(i-j,0) for j,h in samples) for i in range(7)]

    cases=partial=raised=0
    for rho in (Q(1,4),Q(1,2),Q(3,4)):
        for center in (Q(3,2),Q(8,3),Q(5)):
            values=[rho*j-abs(j-center)/5 for j in range(7)]
            for mask in range(1,128):
                lower=[(j,values[j]-Q((2*j+1)%4,3)) for j in range(7) if mask>>j&1]
                hi=[ceil(v) for v in values]
                lo=extension([(j,floor(v)) for j,v in lower])
                for phase in (Q(-9,7),Q(-1,2),Q(0),Q(2,5),Q(8,3)):
                    shifted=[ceil(v+phase) for v in values]
                    actual=extension([(j,ceil(v+phase)) for j,v in lower])
                    for h in (hi,lo,shifted,actual):
                        require(all(y-x in (0,1) for x,y in zip(h,h[1:])),"admissibility")
                    require(all(lo[j]+floor(phase)<=actual[j]<=shifted[j]<=hi[j]+ceil(phase)
                                for j in range(7)), "vertical shift rounding")
                    # A least extension can lift another point above its own
                    # constraint. The lower bound in (22) is one-sided.
                    require(all(v+phase-lo[j]-floor(phase)<2 for j,v in lower),
                            "lower point cost")
                    raised+=int(any(v+phase<lo[j]+floor(phase) for j,v in lower))
                    require(all(0<=hi[j]+ceil(phase)-v-phase<2 for j,v in enumerate(values)),
                            "upper point cost")
                    cases+=1
                    partial+=int(mask!=127)
    witness=extension([(2,floor(Q(1,15))),(3,floor(-Q(11,20)))])
    require(witness[3]==0>-Q(11,20) and raised>0,"strict lift of a second constraint")
    return dict(phases=cases,partial_support=partial,strict_lifts=raised)


def source_mass():
    # Choose exp(beta) to be a perfect denominator-th power and evaluate
    # every exponential as a rational number. Flat seed uses floor(rho*i).
    tests=0
    evidence=None
    for den,num in ((2,1),(3,1),(3,2),(5,2),(5,4)):
        for t in (2,5,9,16,41,100,511):
            root=Q(t+1,t)
            value=root**den
            w=1/(value-1)
            W=1+w
            left=1/(root**(den-num)-1)
            right=1/(root**num-1)
            total=1+left+right
            for size in (1,2,5,9):
                partial=sum(root**(den*min(i,0)-num*i) for i in range(-size,size+1))
                tail=left/root**((den-num)*size)+right/root**(num*size)
                require(total==partial+tail,"two-sided exponential mass")
                tests+=1
            cell=(W*W).__ceil__()
            ratio=Q(total,cell)
            # Track the centered correction after multiplying by m/W.
            require(1<=ratio*cell/W<=10,"mass normalization")
            if t==511 and den==2:
                require(total<cell/value,"wedge and plateau separated")
                evidence=dict(W=str(W),width=cell,total=str(total),
                              normalized_mass=str(ratio))
    # Algebraic critical-window example n=2^(3k) and W=2^k/k.
    # With 3k log(2)=log n, W log W / n^(1/3) = log(2) - log(k)/k.
    for j in range(3,11):
        k=2**j
        require(Q(k-j,k)==1-Q(j,k),"logarithmic correction in base two")
    return dict(mass_identities=tests,half_density=evidence)


def finite_range():
    def prefix(x):
        return tuple(accumulate(x))

    def arrow(x,j):
        t=list(x)
        if x[0] and not x[j]:
            t[j],t[0]=1,0
        return tuple(t)

    def dominates(x,y):
        return all(a>=b for a,b in zip(prefix(x),prefix(y)))

    obstructions={}
    for d in (1,2,3,4):
        sample=list(product((0,1),repeat=d+1))
        bad=[(x,y) for x,y in product(sample,repeat=2) if dominates(x,y)
             and not dominates(arrow(x,d),arrow(y,d))]
        obstructions[d]=len(bad)
        if d==1:
            require(not bad,"nearest-neighbour order")
        else:
            require(bad,"overtaking witness missing")
            if d==2:
                require(((1,0,0),(0,1,0)) in bad,"specified long-jump witness")
    frozen=0
    for d in range(2,10):
        for pattern in product((0,1),repeat=d):
            if sum(pattern) in (0,d):
                continue
            x=pattern*8
            rho=Q(sum(pattern),d)
            require(all(x[i]==x[i+d] for i in range(len(x)-d)),"frozen class")
            require(max(abs(h-rho*i) for i,h in enumerate(prefix(x),1))<=d,
                    "bounded discrepancy")
            require(rho*(1-rho)>0,"positive proposed centering")
            frozen+=1
    return dict(order_failures=obstructions,immobile_periodic_patterns=frozen)



def upper_tail_characterization():
    velocities=annuli=intervals=joins=0
    # Check the change of reference frame algebra for both fluxes:
    # j(r)=r(1-r) and the geometric queue j(r)=r/(1+r).
    for rho,d in product((Q(i,12) for i in range(1,12)),repeat=2):
        for duration in (Q(1),Q(3,2),Q(19)):
            for model in (0,1):
                if model==0:
                    flux=lambda x:x*(1-x)
                    speed=lambda x:1-2*x
                    form=(d-rho)**2
                else:
                    flux=lambda x:x/(1+x)
                    speed=lambda x:1/(1+x)**2
                    form=(d-rho)**2/((1+rho)*(1+d)**2)
                x=duration*(speed(rho)-speed(d))
                y=duration*speed(rho)
                actual=rho*x+d*(y-x)-duration*flux(d)
                loss=rho*y-duration*flux(rho)-actual
                require(loss==duration*form and 0<=loss<=8*x*x/duration,
                        "displacement charge in the changed frame")
                velocities+=1
    # Margin in units r^2/T. Extra tilt displacement costs T theta^2 / 4.
    for h in range(257):
        z=1+Q(h,1024)
        require(2*z-Q(5,4)-z*z/4>=Q(1,2),"annulus input slack")
        require(-Q(5,4)+1==-Q(1,4),"annulus output slack")
        annuli+=1
    # Check the actual depths of the leaves in the outward-to-inward
    # restriction tree. Zero denotes the central interval.
    for n in range(1,33):
        def side(sign):
            tree={sign*n:0}
            for j in range(n-1,0,-1):
                tree={i:v+1 for i,v in tree.items()}
                tree[sign*j]=1
            return tree
        depths={j:v+2 for j,v in side(-1).items()}
        depths.update({j:v+1 for j,v in side(+1).items()})
        depths[0]=2
        require(all(v<=abs(j)+4 for j,v in depths.items()),"accumulated join errors")
        joins+=len(depths)
    # Effective maxima. With exp(beta)=4 and rho=1/2 the centered
    # exponentials are rational even when the height is half-integral.
    for words in product(product((0,1),repeat=5),repeat=2):
        def heights(word):
            return list(accumulate(word,initial=0))
        a,b=map(heights,words)
        for shift in (-1,0,1):
            x=[Q(2)**(2*u-i) for i,u in enumerate(a)]
            y=[Q(2)**(2*(u+shift)-i) for i,u in enumerate(b)]
            for i,j in ((0,3),(1,5),(0,6)):
                s=max(sum(x[i:j]),sum(y[i:j]))
                t=sum(map(max,x[i:j],y[i:j]))
                require(s<=t<=2*s,"effective maximum inequality")
                intervals+=1
    return dict(changed_frames=velocities,annulus_margins=annuli,
                maximum_intervals=intervals,join_depths=joins)


def priority_and_shear():
    """Check the cumulative updates and the signed pin change of (33)."""
    pairs=queues=shears=composition=0
    for i,j in product(range(5),repeat=2):  # 4 denotes a vacancy
        u,v=(j,i) if i<j else (i,j)
        for k in range(4):
            x,y=int(i<=k),int(j<=k)
            require((int(u<=k),int(v<=k))==(min(x,y),max(x,y)),
                    "exclusion priority projection")
            pairs+=1
    for sizes in product(range(4),repeat=3):
        totals=[sum(sizes[:i+1]) for i in range(3)]
        # Exercise both an increasing rate and one with a plateau.
        for rate in (g,lambda k:min(k,2)):
            for u in [Q(k,8) for k in range(1,17)] + [rate(k) for k in range(1,10)]:
                chosen=next((i for i,r in enumerate(totals) if rate(r)>=u),3)
                require(chosen==3 or sizes[chosen]>0,"empty class service")
                for k,r in enumerate(totals):
                    require((chosen<=k)==(u<=rate(r)),"queue priority projection")
                    queues+=1
    def pin(x,s,z):
        return z*x-z*z*s/4
    for s,t in ((-3,-1),(-2,0),(-1,3),(0,2),(1,4)):
        for x,y,z in product((Q(-5,3),Q(-1,7),Q(0),Q(1,2),Q(2)),repeat=3):
            u,v=x-z*s/2,y-z*t/2
            gauge=pin(x,s,z)-pin(y,t,z)
            require(-(v-u)**2/(t-s)+gauge==-(y-x)**2/(t-s),
                    "parabolic sign after shear")
            # Pin changes from the quadratic flux increment in trimmed units.
            require(z*u+z*z*s/4==pin(x,s,z),"source pin")
            require(z*v+z*z*t/4==pin(y,t,z),"output pin")
            shears+=1
            for h in (Q(-3,2),Q(0),Q(8,7)):
                require(gauge+pin(u,s,h)-pin(v,t,h)==pin(x,s,z+h)-pin(y,t,z+h),
                        "composition of nearby frames")
                composition+=1
    return dict(priority_pairs=pairs,priority_services=queues,
                shear_identities=shears,shear_compositions=composition)


def past_and_future():
    """A finite noisy past can determine a trace despite a fresh future."""
    tests=0
    for numer in range(1,6):
        for denom in (7,9,13):
            q=Q(numer,denom)
            p=Q(2,5)
            # Use two past states and a separate independent update.
            states=[(x,y,(q if x else 1-q)*(p if y else 1-p))
                    for x,y in product((0,1),repeat=2)]
            for a in (8,24,64):
                trace=lambda x:Q((a*(1+2*x))//4,a)
                E=lambda f:sum(m*f(x,y) for x,y,m in states)
                mean=E(lambda x,y:trace(x))
                require(E(lambda x,y:y*trace(x))==p*mean,
                        "future independent of past trace")
                cov=E(lambda x,y:x*trace(x))-q*mean
                require(cov==q*(1-q)/2>0,"trace retains past")
                for x,y,_ in states:
                    for i in range(-4,5):
                        h=i//2+int(a*trace(x))
                        require(abs((h-Q(i,2))/a-trace(x))<=Q(1,a),
                                "rounded flat recovery")
                        tests+=1
    return dict(finite_laws=45,flat_coordinates=tests)


def residue_mixing():
    """Slow-time drift, entropy integrand, current and dissipation in (34)-(41)."""
    cycles=entries=adjoints=periods=contractions=0
    for d in (2,3,4,5):
        for r in product((Q(0),Q(1,5),Q(3,4),Q(1)),repeat=d):
            avg=sum(r)/d
            v=sum((x-avg)**2 for x in r)/d
            require(sum(x*(1-x) for x in r)/d==avg*(1-avg)-v,
                    "current deficit by variance")
            periods+=1
            for z in {1,-1,2,d}:
                deriv=[r[(i-z)%d]*(1-r[i])-r[i]*(1-r[(i+z)%d])
                       for i in range(d)]
                diff=[r[(i+z)%d]-r[i] for i in range(d)]
                energy=sum((r[i]-avg)*deriv[i] for i in range(d))
                sq=sum(b*b for b in diff)
                require(sum(deriv)==0 and
                        all((x>min(r) or dx>=0) and (x<max(r) or dx<=0)
                            for x,dx in zip(r,deriv)), "residue maximum principle")
                require(energy==-sq/2+sum(b**3 for b in diff)/3 and
                        energy<=-sq/6,"residue dissipation")
                if d==2 and abs(z)==1:
                    require(deriv[0]-deriv[1]==-2*(r[0]-r[1]),
                            "alternating decay rate")
                cycles+=1
    for a,b in product((Q(1,32),Q(1,5),Q(1,2),Q(4,5),Q(31,32)),repeat=2):
        for x,y in product((0,1),repeat=2):
            adj=a*(1-b)/((1-a)*b)*(1-x)*y-x*(1-y)
            centered=-(1-b)/(1-a)*(x-a)+a/b*(y-b)
            centered+=(b-a)/((1-a)*b)*(x-a)*(y-b)
            require(adj==centered,"slow directed edge adjoint")
            entries+=1
    # Evaluate the whole moving product likelihood on actual rings.
    for r in [(Q(1,8),Q(7,8)),(Q(1,4),Q(3,4),Q(2,3)),
              (Q(5,6),Q(2,7),Q(3,8),Q(1,2))]:
        d=len(r)
        J=2*d
        means=r*2
        for z in (1,-1,2,-2,d):
            dr=[r[(i-z)%d]*(1-means[i])-means[i]*(1-r[(i+z)%d]) for i in range(J)]
            for word in product((0,1),repeat=J):
                lhs=rhs=Q(0)
                for i in range(J):
                    j=(i+z)%J
                    x,y=word[i],word[j]
                    a,b=means[i],means[j]
                    lhs+=a*(1-b)/((1-a)*b)*(1-x)*y-x*(1-y)
                    lhs-=dr[i]*(x-a)/(a*(1-a))
                    rhs+=(b-a)/((1-a)*b)*(x-a)*(y-b)
                require(lhs==rhs,"ring entropy cancellation")
                if z==d:
                    require(lhs==0,"fast equilibrium identity")
                adjoints+=1
    for x,y,u,v in product((0,1),repeat=4):
        require(abs(min(x,y)-min(u,v))+abs(max(x,y)-max(u,v))
                <=abs(x-u)+abs(y-v),"Hamming contraction")
        contractions+=1
    for gamma in (Q(1,128),Q(1,7),Q(1,3)):
        for s in (Q(1),Q(1,2),Q(1,3),Q(0)):
            delta=(1-2*gamma)*s
            # s is exp(-2u), derivative wrt u is -2s.
            require(4*(1-2*gamma)**2*s*s/16==delta**2/4,
                    "integrated variance prefactor in (41)")
    require(Q(1,2)-Q(1,4)==Q(1,4) and
            (Q(1,4)-Q(1,12))/2==Q(1,12) and Q(1,12)/2==Q(1,24),
            "two block sizes in (41)")
    return dict(energy_cycles=cycles,periodic_currents=periods,
                edge_adjoint_states=entries,ring_adjoint_states=adjoints,
                hamming_updates=contractions,prefactors=12)


def rare_defects():
    """Both orientations of the slow jump and the small-density bound."""
    transitions=dominations=coefficients=0
    # 1 means a defect in a given residue. Test an attempted birth
    # from even to odd, and a reverse arrow that can only erase a pair.
    for i,j,a,b in product((0,1),repeat=4):
        if a<i or b<j:
            continue
        for direction in (-1,1):
            even,odd=1-i,j
            if direction==1:
                even,odd=min(even,odd),max(even,odd)
                A,B=1,1
            else:
                odd,even=min(even,odd),max(even,odd)
                A,B=a,b
            require(1-even<=A and odd<=B,"one-residue birth comparison")
            transitions+=1
        for holes in (False,True):
            # Defects within a residue sort as particles in one of two directions.
            order=(max,min) if holes else (min,max)
            require(all(f(i,j)<=f(a,b) for f in order),"fast defect order")
            transitions+=1
    for gamma in (Q(1,1000),Q(1,100),Q(1,10),Q(1,3)):
        for index in range(101):
            s=Q(index,100)  # exp(-u)
            p=(1-(1-2*gamma)*s*s)/2
            upper=1-(1-gamma)*s
            require(upper-p==(1-s)**2/2+gamma*s*(1-s) and
                    p<=upper<=p*(1+(1-s)), "defect envelope comparison")
            dominations+=1
            ce=-(1-2*p)/p**2
            co=(1-2*p)/(1-p)**2
            require(abs(ce+co)<=-ce and -ce*p==(1-2*p)/p,
                    "paired entropy coefficient")
            for X,Y in product((Q(0),p,-p,1-p),repeat=2):
                require(abs((ce+co)*X*Y/2)<=-ce*(X*X+Y*Y)/4,
                        "coefficient per site, two residues per period")
                coefficients+=1
    # Test (43) before the absolute value by averaging all cyclic shifts.
    telescopes=0
    for size in (2,3,4):
        for bits in product((0,1),repeat=2*size):
            u,v=bits[:size],bits[size:]
            for k in (1,2,3):
                for r in (-2,0,1,3):
                    # Multiply the covariance difference by size*k**2.
                    left=right=0
                    for i in range(size):
                        x=sum(u[(i+a)%size] for a in range(k))
                        y=sum(v[(i+a)%size] for a in range(k))
                        left+=k*k*u[i]*v[(i+r)%size]-x*y
                        signed=0
                        for a,b in product(range(k),repeat=2):
                            lo,hi=sorted((b-a,r))
                            signed+=(1 if r>=b-a else -1)*sum(
                                v[(i+j)%size] for j in range(lo+1,hi+1))
                        right+=(u[i]-u[(i+1)%size])*signed
                    require(left==right,"signed intervals in the two-residue exchange")
                    telescopes+=1
    # Powers of epsilon. The horizon M is little-o of epsilon**(-g).
    g,b,b0=Q(1,5),Q(2,5),Q(9,10)
    require(6*Q(1,64)+Q(1,8)<Q(1,4),"truncation margin")
    require(1-2*b-g==0 and b-g==1-b-2*g==g,"entropy powers")
    require(b0/2-2*g==Q(1,20) and b0>2*g and b0<1 and
            (1-g)/2>0,"current, boundary and martingale powers")
    require(1/(1+g)==Q(5,6),"strict lower endpoint in n")
    return dict(defect_order=transitions,domination_parameters=dominations,
                entropy_pairs=coefficients,exchange_identities=telescopes,
                limiting_power=str(g),strict_lower_endpoint=str(1/(1+g)))


if __name__=="__main__":
    new=(exclusion_crossings,conditional_colours,exclusion_generator,finite_resolvent,
         slab_and_mesh,lattice_envelopes,source_mass,finite_range,upper_tail_characterization,
         priority_and_shear,past_and_future,residue_mixing,rare_defects)
    old=(finite_control,rings,colours,blocks,exponents,crossing_profiles,
         cuts_and_tails,fourier_burgers,slab_checks,label_departure,nongeometric_rate,
         one_sided,ratio_at_last_red,bounded_slope_majorant,smooth_exchange)
    print(json.dumps({"new":{fn.__name__:fn() for fn in new},
                      "appendices":{fn.__name__:fn() for fn in old}},
                     indent=2,sort_keys=True))
    print("PASS | exact finite diagnostics only | no stochastic limit certified")



# Appendix L. Preserve the complete independent-review snapshot above.
def long_jump_order():
    """Enumerate local rank requests, including blocks unordered outside."""
    cases=requests=outside=both=short=0
    lengths=6
    example=None
    def levels(w,c):
        return tuple(accumulate(w,initial=c))
    words=list(product((0,1),repeat=lengths))
    for U,V in product(words,repeat=2):
        v=levels(V,0)
        for offset in range(-2,4):
            u=levels(U,offset)
            pairs=((U,V,u,v),
                   (tuple(1-x for x in V),tuple(1-x for x in U),
                    tuple(i-x for i,x in enumerate(v)),
                    tuple(i-x for i,x in enumerate(u))))
            for above,below,h,g0 in pairs:
                cases+=1
                matched=set()
                gaps=[a-b for a,b in zip(h,g0)]
                particles={g0[i]:i for i in range(1,lengths+1) if below[i-1]}
                holes={i-g0[i]:i for i in range(1,lengths+1) if not below[i-1]}
                for i in range(1,lengths):
                    if not above[i-1]:
                        continue
                    for j in range(i+1,lengths+1):
                        if above[j-1] or min(gaps[i-1:j+1])<0:
                            continue
                        contact=[x for x in range(i,j) if gaps[x]==0]
                        if not contact:
                            continue
                        a=particles[h[i]]
                        b=holes[j-h[j]]
                        require(i<=a<=min(contact)<=max(contact)<b<=j,
                                "rank interval containment")
                        require((a,b) not in matched,"request injectivity")
                        matched.add((a,b))
                        requests+=1
                        short+=int(a>i or b<j)
                        both+=int(a>i and b<j)
                        outside+=int(min(gaps)<0)
                        require(all(gaps[x]-int(i<=x<j)+int(a<=x<b)>=0
                                    for x in range(i-1,j+1)),
                                "paired cutwise order")
                        require(all(int(j-i<=k)<=int(b-a<=k)
                                    for k in range(1,lengths)),
                                "all decreasing rate budgets")
                        if a>i and b<j:
                            example=(above,below,i,j,a,b)
    require(outside and both and example,"nontrivial local shortening")
    witnesses=0
    for l in range(1,13):
        # Rightward crossing pairs through zero. Reflecting colors and
        # interchanging upper and lower gives the negative direction.
        for sign in (-1,1):
            def occupations(site):
                return {i:int((i<=0 and i==site) or (i>0 and i!=l))
                        for i in range(-14,15)}
            def leftward_complement(x):
                return {i:1-v for i,v in x.items()}
            U,V=occupations(-1),occupations(0)
            if sign<0:
                U,V=leftward_complement(V),leftward_complement(U)
            def profile(word):
                return [sum(word[j] for j in word if 0<j<=i)
                        -sum(word[j] for j in word if i<j<=0)
                        for i in range(-14,15)]
            require(all(a>=b for a,b in zip(profile(U),profile(V))),
                    "generator counterexample order")
            def lengths_at_cut(word):
                return [abs(i-j) for i in word for j in word if word[i] and not word[j]
                        and ((i<=0<j) if sign>0 else (j<=0<i))]
            if sign<0:
                U,V=V,U
            require(lengths_at_cut(U)==[l+1] and lengths_at_cut(V)==[l],
                    "generator necessity for a rate increase")
            witnesses+=1
    return dict(local_orders=cases,requests=requests,shortened=short,
                both_endpoints=both,unordered_outside=outside,rate_witnesses=witnesses)


def sector_and_patches():
    """Fibre balance and the margins where a regional comparison changes."""
    fibres=states=ramps=layers=0
    for m in range(2,10):
        for k in range(m+1):
            words=[x for x in product((0,1),repeat=m) if sum(x)==k]
            index={w:i for i,w in enumerate(words)}
            for forward in (True,False):
                incoming=[0]*len(words)
                outgoing=[0]*len(words)
                for row,w in enumerate(words):
                    moves=[(0,m-1,1)]+[(i,i+1,-1) for i in range(m-1)]
                    for i,j,d in moves:
                        if not forward:
                            i,j=j,i
                        if w[i] and not w[j]:
                            arr=list(w)
                            arr[i],arr[j]=0,1
                            incoming[index[tuple(arr)]]+=d
                            outgoing[row]+=d
                require(incoming==outgoing,"row and column cancellation on a fibre")
                fibres+=1
                states+=len(words)
    for C in (Q(0),Q(1,2),Q(4),Q(35,2)):
        D=11*(1+C)
        for R in range(1,81):
            require(C*(1+Q(3,2)*R)+5 < D*R and
                    4*D*R-C*(1+2*R)-2 > 2*D*R and
                    3*D*R-C*(1+Q(17,8)*R) > 2*D*R,
                    "deterministic ramp margins")
            ramps+=1
    for r in range(1,101):
        rate=Q(2,r*(r+1))
        require(sum(k*rate for k in range(1,r+1))==1,
                "normalization for equal rightward rates")
        layers+=1
    return dict(fibres=fibres,oriented_states=states,
                patch_margins=ramps,constant_rate_ranges=layers)


def block_growth():
    """Realize (L10) from every adjacent fibre pair on blocks up to length 10."""
    count=steps=extending=0
    longest=0
    for m in range(2,11):
        for lo in product((0,1),repeat=m):
            for j in range(m-1):
                if lo[j:j+2]!=(0,1):
                    continue
                lower=list(lo)
                upper=list(lo)
                upper[j:j+2]=[1,0]
                cut=j
                count+=1
                path=0
                while True:
                    h=list(accumulate(upper))
                    g0=list(accumulate(lower))
                    strict=[i for i in range(m-1) if h[i]>g0[i]]
                    require(h[-1]==g0[-1] and min(h[i]-g0[i] for i in range(m))>=0,
                            "block order")
                    require(strict==list(range(strict[0],strict[-1]+1)),
                            "contiguous strict block")
                    boundary=len(strict)<m-1
                    if boundary:
                        cut=strict[0]-1 if strict[0]>0 else strict[-1]+1
                        extending+=1
                    else:
                        options=[i for i in strict if upper[i:i+2]==[0,1]
                                 or lower[i:i+2]==[1,0]]
                        if not options:
                            break
                        cut=options[0]
                    if upper[cut:cut+2]==[0,1]:
                        require(h[cut]>g0[cut] or lower[cut:cut+2]!=[0,1],
                                "individual valley slack")
                        upper[cut:cut+2]=[1,0]
                    else:
                        require(lower[cut:cut+2]==[1,0] and
                                (h[cut]>g0[cut] or upper[cut:cut+2]!=[1,0]),
                                "individual peak slack")
                        lower[cut:cut+2]=[0,1]
                    path+=1
                    require(path<=m*m,"finite block growth")
                require(upper==sorted(lo,reverse=True) and lower==sorted(lo),
                        "both fibre extremes")
                longest=max(longest,path)
                steps+=path
    return dict(fibre_pairs=count,individual_moves=steps,
                extending_moves=extending,longest_path=longest)


if __name__=="__main__":
    print("Appendix L",json.dumps({"long_jump_order":long_jump_order(),
                                  "sector_and_patches":sector_and_patches(),
                                  "block_growth":block_growth()},
                                  sort_keys=True))
    print("PASS | Appendix L finite rank and sector tests only")


# Appendix F. These finite tests supplement the retained baseline above.
def shifted_discrepancies():
    """F2. Localize every change of a shifted negative rank."""
    # Each letter is eta - xi, not an occupation. Moves in either direction
    # also include every possible movement against the direction of an arrow.
    words = moves = deaths = changes = invisible = 0
    for r, K, length in ((2, 7, 10), (3, 10, 14)):
        # Exhaust the shorter words. For length 14 also test both endpoints
        # of the displaced window with an arbitrary intervening jump block.
        if r == 2:
            seq = product((-1, 0, 1), repeat=length)
        else:
            seq = (w[:4]+(0,)*6+w[4:] for w in product((-1,0,1), repeat=8))
        def weights(w):
            p = list(accumulate((int(x == 1) for x in w), initial=0))
            m = list(accumulate((int(x == -1) for x in w), initial=0))
            out = {}
            for i,x in enumerate(w):
                if x == -1:
                    a = p[max(0, i+1-K)]-m[i+1]
                    b = sum(w[:i+1])-w[max(0,i+1-K):i+1].count(1)
                    require(a == b, "F3 count formula")
                    out[i] = a
            return out
        for w in seq:
            words += 1
            before = weights(w)
            for i in range(length):
                if not w[i]:
                    continue
                for j in range(max(0,i-r),min(length,i+r+1)):
                    if w[j] == w[i] or (w[j] and j < i):
                        continue
                    qword = list(w)
                    qword[i] = 0
                    if w[j]:
                        qword[j] = 0
                        neg = i if w[i] == -1 else j
                        deaths += 1
                        after = weights(qword)
                        require(set(after) == set(before)-{neg}, "F4 loss")
                        for x,b in after.items():
                            if b != before[x]:
                                require(abs(b-before[x]) == 1 and
                                        abs(x-neg) <= K+2*r+2 and
                                        abs(before[x]-before[neg]) <= 2*(K+2*r+2),
                                        "F4 death window")
                        continue
                    qword[j] = w[i]
                    moves += 1
                    after = weights(qword)
                    require(len(before) == len(after), "F4 transport length")
                    invisible += int(list(before.values()) == list(after.values())
                                     and any(w[k] == -w[i]
                                             for k in range(min(i,j)+1,max(i,j))))
                    for x,y in zip(before,after):
                        require(abs(x-y) <= r, "F4 sorted negative displacement")
                        if before[x] == after[y]:
                            continue
                        changes += 1
                        require(abs(before[x]-after[y]) <= r and
                                any(w[k] == 1 and abs(k-x+K) <= 2*r
                                    for k in range(length)), "F4 uncharged move")
    require(min(moves,deaths,changes,invisible)>0, "F4 vacuous checks")
    return dict(words=words,moves=moves,deaths=deaths,exposed_changes=changes,
                overjumps_without_rank_change=invisible)


def generating_paths():
    """Directed encounter, cancellation and the undirected exchange path."""
    from math import gcd
    cases = excluded = paths = swaps = forced = max_length = 0
    jumps = (-3,-2,-1,1,2,3)
    for switches in product((0,1),repeat=len(jumps)):
        S = tuple(x for x,flag in zip(jumps,switches) if flag)
        if not S or max(S)<0:
            continue
        if gcd(*S)>1:
            excluded += 1
            continue
        cases += 1
        r = max(map(abs,S))
        b = min(x for x in S if x>0)
        routes = {0:()}
        for _ in range(b):
            for path in list(routes.values()):
                for z in S:
                    routes.setdefault((sum(path)+z)%b,path+(z,))
        require(len(routes)==b,"F2 directed residues")
        K = max(3*r+1,2*r+max(map(sum,routes.values())))
        for L in range(K-2*r,K+2*r+1):
            route = routes[L%b]
            diff = L-sum(route)
            require(diff>=0 and diff%b==0,"F2 extension")
            sites=[0]
            for z in route+(b,)*(diff//b):
                y=sites[-1]+z
                if y in sites:
                    sites=sites[:sites.index(y)+1]
                else:
                    sites.append(y)
            require(sites[-1]==L and all(y-x in S for x,y in zip(sites,sites[1:])),
                    "F2 simple directed path")
            paths += 1
            max_length=max(max_length,len(sites)-1)
        # BFS for a path in the undirected support from 0 to 1.
        support=set(S)|{-z for z in S}
        reaches={0:[0]}
        for _ in range(6):
            if 1 in reaches: break
            for x,p in list(reaches.items()):
                for z in sorted(support):
                    reaches.setdefault(x+z,p+[x+z])
        path=reaches[1]
        for initial in product((0,1),repeat=len(path)):
            bits=dict(zip(path,initial))
            target=dict(bits)
            target[0],target[1]=target[1],target[0]
            edges=list(zip(path,path[1:]))
            for x,y in edges+edges[:-1][::-1]:
                require(y-x in support,"F3 edge outside support")
                bits[x],bits[y]=bits[y],bits[x]
            require(bits==target,"F3 nearest swap path")
            swaps+=1
    for m in range(2,8):
        for interior in product(((0,0),(0,1),(1,0),(1,1)),repeat=m-2):
            for start,end in (((1,0),(0,1)),((0,1),(1,0))):
                w=[start]+list(interior)+[end]
                before=sum(a!=b for a,b in w)
                for _ in range(m):
                    for i in range(m-1):
                        w[i],w[i+1]=tuple(map(min,w[i],w[i+1])),tuple(map(max,w[i],w[i+1]))
                require(sum(a!=b for a,b in w)<=before-2, "F5 forced death")
                forced+=1
    return dict(supports=cases,nongenerating=excluded,directed_paths=paths,
                longest_path=max_length,endpoint_transpositions=swaps,
                path_annihilations=forced)


def positive_test_energy():
    """F7. Test the two adjoint entropy identities on real exclusion rings.

    phi(x)=x^2 and x^3 give rational chain rules. The separate lower
    bound for x log x is checked by the rational derivative inequality.
    """
    chain = edges = orientations = scalar = 0
    for J in (7,8):
        for support in ({2:Q(1,5),3:Q(1,5)},{-2:Q(1,4),3:Q(1,2)}):
            for sign in (1,-1):
                rates={sign*k:v for k,v in support.items()}
                orientations+=1
                rows=list(product((0,1),repeat=J))
                V={x:Q(1+sum((i%3+1)*a for i,a in enumerate(x)),20)
                   for x in rows}
                W={x:Q(1+sum((i%4+1)*(1-a) for i,a in enumerate(x)),25)
                   for x in rows}
                fw={x:Q(0) for x in rows}
                adj={x:Q(0) for x in rows}
                rhs={2:Q(0),3:Q(0)}
                for x in rows:
                    for i in range(J):
                        for k,rate in rates.items():
                            j=(i+k)%J
                            if not x[i] or x[j]: continue
                            y=list(x)
                            y[i],y[j]=0,1
                            y=tuple(y)
                            edges+=1
                            fw[x]+=rate*(W[y]-W[x])
                            adj[y]+=rate*(V[x]-V[y])
                            for d in (2,3):
                                rhs[d]+=rate*V[x]*(W[y]**d-W[x]**d
                                        -d*W[x]**(d-1)*(W[y]-W[x]))
                require(sum(adj[x]*W[x]-V[x]*fw[x] for x in rows)==0,
                        "F7 adjoint")
                for d in (2,3):
                    lhs=sum(adj[x]*W[x]**d-d*V[x]*W[x]**(d-1)*fw[x] for x in rows)
                    require(lhs==rhs[d] and lhs>0,"F7 directed entropy")
                    chain+=1
    for a,b in product(range(1,33),repeat=2):
        # For t between a,b the integrand phi''(t) = 1/t.
        low,high=sorted((a,b))
        for t in (low,Q(low+high,2),high):
            require(Q(1)/t >= Q(1,high) >= Q(1,32*a),"F7 Hessian")
            scalar+=1
    return dict(edges=edges,orientations=orientations,polynomial_chain=chain,
                entropy_curvatures=scalar)


def parabolic_trial():
    """Check both affine-frame signs and the scale separation in F17-F21."""
    flux=lambda x:x*(1-x)
    signs = remainders = scales = 0
    for rho,T,X,u,B in product((Q(1,4),Q(1,2),Q(3,4)),(1,2),
                                 range(-4,5),range(1,9),(Q(1,16),Q(1,8))):
        v=1-2*rho
        for lower in (False,True):
            # Use a rational extra time slope, positive for the upper test.
            A=Q(-1) if lower else B
            t=Q(u) if lower else Q((2*T+2)*8-u)
            dt=1 if lower else -1
            m=-Q(1,17) if lower else Q(1,17)
            d=rho+2*A*X/t
            bt=-flux(rho)+m-2*A*X*v/t-dt*A*X**2/t**2
            gap=bt+flux(d)
            target=m+(-3 if lower else B-4*B*B)*X**2/t**2
            require(gap==target and (gap<0)==lower,"F17 flux gap")
            signs+=1
            for change,q,y in product((Q(-1,8),0,Q(1,8)),(Q(1,4),Q(1,2)),(-1,0,1)):
                dd=d+change
                step=-(1-2*dd)*q+y
                z=step+v*q
                residual=(rho-dd)*step+(flux(rho)-flux(dd)-m)*q
                residual+=A*((X+z)**2/(t-dt*q)-X**2/t)
                # Exact quadratic-over-linear tangent remainder.
                predicted=-(gap+change**2)*q-change*y
                predicted+=A*(z+dt*X*q/t)**2/(t-dt*q)
                require(predicted==residual,"F20 tangent expansion")
                remainders+=1
    for j in range(1,9):
        for k in range(1,3*j+1):
            R=2**(6*k)
            t=2**(54*j)
            h=t//R**2
            l=2**(36*j)//R
            e=2**(18*j-3*k)
            require(e*e==l and R*R*h==t and
                    e*e*R==2**(36*j) and
                    l*l*R*R==2**(72*j) and
                    h**2*R==e**6 and h**3>=t,
                    "F19 dyadic scales")
            scales+=1
    return dict(flux_signs=signs,tangent_remainders=remainders,
                exact_dyadic_scales=scales)


if __name__=="__main__":
    print("Appendix F",json.dumps({f.__name__:f() for f in (
        shifted_discrepancies,generating_paths,positive_test_energy,parabolic_trial)},
        sort_keys=True))
    print("PASS | Appendix F finite identities and paths only")

# Appendices Q and I. All probabilities in these tests are rational.
def queue_capacity():
    from math import gcd
    traffic = cuts = curvature = powers = stacks = residues = deficits = 0
    critical = balances = duality = 0
    for mask in product(range(3),repeat=4):
        if not any(mask): continue
        Z = sum((i+1)*z for i,z in enumerate(mask))
        rates = {i+1:Q(z,Z) for i,z in enumerate(mask) if z}
        h=gcd(*rates)
        if h!=1:
            reduced={z//h:h*y for z,y in rates.items()}
            require(gcd(*reduced)==1 and sum(z*y for z,y in reduced.items())==1,
                    "Q5 residue normalization")
            for J in range(1,max(rates)+1):
                widths=[sum(i%h==a for i in range(1-J,1)) for a in range(h)]
                caps=[sum(y*min(z,w) for z,y in reduced.items()) for w in widths]
                require(sum(caps)/h==sum(y*min(z,J) for z,y in rates.items()),
                        "Q5 sum of boundary currents")
                residues+=1
            continue
        r = max(rates)
        total = sum(rates.values())
        routing = {i:x/total for i,x in rates.items()}
        # Common power of companion recurrence. Track support of each row.
        reach = [{i} for i in range(r)]
        for t in range(1,4*r*r+1):
            reach = [set().union(*(reach[j-1] for j in rates))]+reach[:-1]
            if all(len(s)==r for s in reach): break
        require(all(len(s)==r for s in reach),"Q2 primitive companion")
        powers+=1
        previous=0
        for J in range(1,r+2):
            c=sum(rate*min(z,J) for z,rate in rates.items())
            edges=sum(rate for i in range(1-J,1)
                      for z,rate in rates.items() if i+z>0)
            require(c==edges and previous<=c<=1 and
                    (c==1)==(J>=r),"Q1 saturated capacity")
            previous=c
            u={i:int(1-J<=i) for i in range(1-r,1)}
            for i in range(1,20):
                u[i]=sum(p*u[i-z] for z,p in routing.items())
                require(0<=u[i]<=1,"Q2 renewal")
                # Include source jumps passing over the tested cut.
                flow=sum(p*sum(u[j] for j in range(i-z+1,i+1))
                         for z,p in rates.items())
                require(flow==c,"Q2 constant flow across prefix")
                cuts+=1
            if J<r:
                # u_i=1 is possible only if the stack contains all
                # predecessors of the first critical site.
                sites=[i for i in range(1,20) if u[i]==1]
                require(bool(sites)==(J>r-min(rates)) and
                        (not sites or sites[0]==r-J+1),"Q7 first critical site")
                if set(rates)=={3,4} and J==3:
                    require(sites==[2,3,6],"Q7 two levels of full supply")
                critical+=1
                # Conservation for arbitrary test masses, independently of
                # the nonlinear equation determining the actual k_i.
                q={i:Q(0) for i in range(1-r,1)}
                K=Q(0)
                for i in range(1,20):
                    mass=Q(i,7) if u[i]==1 else Q(0)
                    K+=mass
                    q[i]=(mass+sum(x*q[i-z] for z,x in rates.items()))/total
                    through=sum(x*sum(q[h] for h in range(i-z+1,i+1))
                                for z,x in rates.items())
                    require(through==K and (u[i]>0 or not q[i]),
                            "Q12 prefix deficit balance")
                    balances+=1
            traffic+=1
            for rho in (Q(1,6),Q(1,3),Q(2,3),1,Q(5,2),8,24):
                rho=Q(rho)
                d=min(rho,c/(1-c)) if c<1 else rho
                current=lambda x:x/(1+x)
                gap=current(rho)-current(d)-(rho-d)/(1+rho)**2
                require(gap==(rho-d)**2/((1+rho)**2*(1+d)) and
                        (gap>0)==(current(rho)>c),"Q3 strict loss")
                curvature+=1
    for J in range(1,4):
        c=Q(min(2,J)+min(3,J),5)
        d=min(Q(1),c/(1-c)) if c<1 else Q(1)
        require(Q(1,2)-d/(1+d)-(1-d)/4==(Q(1,60) if J==1 else 0),
                "Q5 one versus two")
        for n in range(4,60):
            H=lambda i:min(-J*n*n,i) if i<-J else n*n*min(i,0)
            for x in (-J*n*n-1,-J*n*n,-J-1,-J,-1,0,1,n):
                require(H(x-1)<=H(x)<=x and
                        (x>0 or x<=-J or H(x)-H(x-1)==n*n),
                        "Q5 finite stacks")
                stacks+=1
    # Constant-service flux as an algebraic check of the tangent loss.
    # The supply c here is externally thinned, not a finite-stack deficit.
    for rho in (Q(1,3),Q(1),Q(5,2),Q(8)):
        z=rho/(1+rho)
        v=1/(1+rho)**2
        lam=2/(1+rho)**3
        for i in range(1,10):
            c=z*Q(i,10)
            d=c/(1-c)
            require(z-c-(rho-d)*v==(z-c)**2/(1-c) and
                    1/(1-z)==lam/(2*v*v),"Q8 quadratic coefficient")
            deficits+=1
    b=Q(2,3)
    require(1-b+(2*b-1)==1-b+b/2==b and b-1==-Q(1,3),
            "Q9 dyadic time powers")
    # Equal rates at 3,4 with J=3, alpha=1/8. In units of k_2=k_3,
    # the second-level mass z solves z*(1+z)^8=1. Test the factor beta
    # on the integrated upstream deficit by isolating the root.
    beta=Q(8,9)
    lo,hi=Q(1,5),Q(1,4)
    require(lo*(lo+1)**8<1<hi*(hi+1)**8 and lo*(lo+1/beta)**8>1,
            "Q12 cumulative versus instantaneous deficit")
    for alpha in (Q(1,16),Q(1,8),Q(1,5),Q(1,4)):
        beta=1/(1+alpha)
        b=1/(2-beta)
        require(b*beta==2*b-1==1/(1+2*alpha) and
                (b*beta>Q(2,3))==(alpha<Q(1,4)),"Q10 scaling")
        for v,lam,t,w,y in product((Q(1,5),Q(1),Q(2)),repeat=5):
            x=w*lam*t/v-v*y
            reward=w*y/beta
            lower=reward-max(0,x+v*y)**2/(2*lam*t)
            upper=reward-w*y-w*x/v+t*lam*w*w/(2*v*v)
            require(x+v*y>0 and lower==upper,"Q11 matching dual costs")
            duality+=1
    return dict(kernels=powers,traffic_profiles=traffic,conserved_cuts=cuts,
                critical_tests=critical,deficit_balances=balances,dual_costs=duality,
                residue_sums=residues,quadratic_deficits=deficits,
                exact_gap_tests=curvature,stack_sites=stacks,
                one_site="1/60",two_sites="0")


def queue_offsets():
    """Virtual tokens and the prefix identity, then every service order
    on small networks using site-specific shifted destination lists."""
    paths = rejected = orders = updates = contacts = shifted = covered = 0
    # Check the comparison on small strings including feasible offsets
    # well below the asymptotic buffer. Failure is allowed only beforehand.
    for m in (3,4):
        for delta in product((-1,0,1),repeat=m):
            for seed in (2,4):
                gap=list(accumulate(delta,initial=seed))
                if min(gap)<0: continue
                for phase in product((0,1),repeat=m):
                    routes=[[2+(p+j)%2 for j in range(64)] for p in phase]
                    e=[seed//2,seed//2]+[0]*(m-2)
                    offsets=[]
                    pending=[0]*(m+3)
                    for i in range(m):
                        b=e[i]+delta[i]+pending[i]
                        if b<0: break
                        offsets.append(b)
                        for z in routes[i][:b]:
                            pending[i+z]+=1
                        require(sum(pending[i+1:])==
                                gap[i+1]-seed+sum(e[:i+1])<=gap[i+1],
                                "Q5 virtual flux")
                    if len(offsets)!=m:
                        rejected+=1
                        continue
                    paths+=1
                    # Full enumeration for the small string. Test both
                    # forward and reverse sweeps for the longer string.
                    schedule_list=(product(range(m),repeat=4) if m==3 else
                                   (list(range(m))*3,list(range(m))[::-1]*3))
                    for seq in schedule_list:
                        orders+=1
                        occ=[[1+d for d in delta],[1]*m]
                        cnt=[[0]*m,[0]*m]
                        diff=gap[1:].copy()
                        for step,i in enumerate(seq):
                            threshold=1+(step%3==2)
                            if cnt[0][i]==cnt[1][i]+offsets[i]:
                                contacts+=1
                                require(occ[0][i]<=occ[1][i]-e[i],"Q6 contact")
                            for w in (0,1):
                                if occ[w][i]<threshold:
                                    continue
                                k=cnt[w][i]+(offsets[i] if w else 0)
                                dest=i+routes[i][k]
                                occ[w][i]-=1
                                if dest<m:
                                    occ[w][dest]+=1
                                cnt[w][i]+=1
                                for j in range(i,min(m,dest)):
                                    diff[j]+=2*w-1
                                if w and offsets[i]: shifted+=1
                                updates+=1
                            require(cnt[0][i]<=cnt[1][i]+offsets[i] and
                                    min(diff)>=0,"Q6 coupled evolution")
                            covered+=1
    require(min(orders,updates,contacts,shifted,rejected)>0,"Q offsets vacuous")
    return dict(feasible=paths,failed_virtual_prefixes=rejected,
                histories=orders,proposals=covered,successful_moves=updates,
                contacts=contacts,shifted_routes=shifted)


def stopped_information():
    """Adaptive two-start examples and the conditional-law distinction."""
    cuts=events=bits=0
    for n in (4,5,6,7):
        counts={}
        for word in product((0,1),repeat=n):
            # Two bounded stopping times, coincident on some histories.
            a=1+word[0]
            b=next((k for k in range(1,n-1) if word[k-1]),n-2)
            last=max(a,b)
            # Condition on ALL observed bits up through the last start.
            key=(a,b,word[:last])
            counts.setdefault(key,{}).setdefault(word[last:],0)
            counts[key][word[last:]]+=1
            events+=1
        for (a,b,prefix),outcomes in counts.items():
            require(len(prefix)==max(a,b) and
                    len(outcomes)==2**(n-len(prefix)) and
                    set(outcomes.values())=={1},"I1 stopped freshness")
            cuts+=1
    for t in range(1,10):
        masses=(Q(t,10),Q(10-t,10))
        for x,y in combinations(range(1,10),2):
            q0,q1=Q(x,10),Q(y,10)
            mean=sum(p*q for p,q in zip(masses,(q0,q1)))
            second=sum(p*q*q for p,q in zip(masses,(q0,q1)))
            conditional1=second/mean
            conditional0=(mean-second)/(1-mean)
            v=mean*(conditional1-mean)**2+(1-mean)*(conditional0-mean)**2
            require(v==(second-mean**2)**2/(mean*(1-mean))>0,
                    "I1 conditional bit")
            bits+=1
    return dict(histories=events,past_atoms=cuts,conditional_bits=bits)


if __name__=="__main__":
    print("Appendices Q and I",json.dumps({f.__name__:f() for f in (
        queue_capacity,queue_offsets,stopped_information)},sort_keys=True))
    print("PASS | finite diagnostics only | no stochastic limit certified")

# I2. A finite exponential family and the first departure at a mixed site.
def biased_initialization():
    masses=ratios=departures=prefixes=0
    for m in range(2,10):
        for base in (tuple(1 for _ in range(m+1)),
                     tuple(1+i*i for i in range(m+1)),
                     tuple(Q(1,factorial(i)) for i in range(m+1))):
            last=None
            for z in (Q(1,8),Q(1,2),Q(2,3),Q(1),Q(3,2),Q(5)):
                w=[base[i]*z**i for i in range(m+1)]
                p=[x/sum(w) for x in w]
                rho=sum(i*x for i,x in enumerate(p))
                chi=sum((i-rho)**2*x for i,x in enumerate(p))
                h=[]
                for k in range(m):
                    a0=sum((i-rho)*p[i] for i in range(k+1,m+1))
                    a1=sum((b-a)*p[a]*p[b] for a in range(k+1)
                           for b in range(k+1,m+1))
                    require(a0==a1 and a0>0,"I2 biased origin")
                    h.append(a1/chi)
                    masses+=1
                require(sum(h)==1,"I2 normalization")
                if last:
                    for i,j in combinations(range(m),2):
                        require(last[i]*h[j]>=last[j]*h[i],"I2 likelihood ratio")
                        ratios+=1
                    require(all(a>=b for a,b in zip(accumulate(last),accumulate(h))),
                            "I2 quantile coupling")
                last=h
    # Blue multiplicity b, red multiplicity a. Both occur at m+1.
    for a,b in product(range(1,9),repeat=2):
        U=(b,b)
        V=(0,a+b)
        C=tuple(map(max,U,V))
        R=tuple(c-u for c,u in zip(C,U))
        B=tuple(c-v for c,v in zip(C,V))
        require(R==(0,a) and B==(b,0),"I2 simultaneous colors")
        if a==b==1:
            require((U,V,C,R,B)==((1,1),(0,2),(1,2),(0,1),(1,0)),
                    "I2 original crossing witness")
        word=[0]*b+[1]*a
        for p in range(len(word)+1):
            require(sum(word[:p])==max(0,p-b),"I2 initial minimal prefix")
            prefixes+=1
        for l,red in product(range(4),range(a+1)):
            prob=(g(l+a)-g(l))/(g(l+a+b)-g(l))
            ref=(1-Q(1,2)**red)/(1-Q(1,2)**(a+b))
            require(prob>=ref,"I2 first departure coupling")
            for u in (Q(0),ref,prob,(prob+ref)/2,(prob+1)/2):
                require(int(u<ref)<=int(u<prob),"I2 shared departure mark")
                departures+=1
    return dict(pair_masses=masses,likelihood_minors=ratios,
                mixed_prefixes=prefixes,first_mark_tests=departures)


if __name__=="__main__":
    print("I2",json.dumps(biased_initialization(),sort_keys=True))
    print("PASS | all 39 finite suites | analytic limits not machine-checked")
