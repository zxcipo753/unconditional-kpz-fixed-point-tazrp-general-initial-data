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


if __name__=="__main__":
    result={fn.__name__:fn() for fn in (finite_control,rings,colours,blocks,exponents,
               crossing_profiles,cuts_and_tails,fourier_burgers,slab_checks,
               label_departure,nongeometric_rate,one_sided,ratio_at_last_red,
               bounded_slope_majorant)}
    print(json.dumps(result,sort_keys=True,indent=2))
    print("PASS | finite algebra and diagnostics only")

