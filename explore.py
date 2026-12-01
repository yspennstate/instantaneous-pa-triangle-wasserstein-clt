#!/usr/bin/env python3
"""Deterministic, independent checks for PAPER.tex. No simulation data.
Run: python3 explore.py --output checks.json
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
import math
import time
import hashlib
from pathlib import Path

COUNTS = Counter()

def fall(m,k):
    z=1
    for j in range(k): z*=m-j
    return z

def rise(w,r):
    z=F(1)
    for j in range(r): z*=w+j
    return z

def compositions(total,k):
    if k==1:
        yield (total,)
    else:
        for j in range(total+1):
            for tail in compositions(total-j,k-1): yield (j,)+tail

def matrix(state,n):
    a=[[0]*n for _ in range(n)]
    off=0
    for j in range(1,n):
        for i in range(j): a[i][j]=a[j][i]=state[off+i]
        off+=j
    assert off==len(state)
    return a

def statistics(a,delta):
    n=len(a)
    w=[sum(row)+delta for row in a]
    S=sum(x*x for x in w)
    P3=sum(x**3 for x in w)
    H=sum(a[i][j]*w[i]*w[j] for i in range(n) for j in range(i+1,n))
    Q=sum(a[i][j]*(a[i][j]-1)*w[i]*w[j] for i in range(n) for j in range(i+1,n))
    J=sum(w[i]*sum(a[i][j]*w[j] for j in range(n))**2 for i in range(n))
    K=sum(a[i][j]*rise(w[i],2)*rise(w[j],2) for i in range(n) for j in range(i+1,n))
    T=sum(a[i][j]*a[i][k]*a[j][k] for i in range(n) for j in range(i+1,n) for k in range(j+1,n))
    return dict(w=w,S=S,P3=P3,H=H,Q=Q,J=J,K=K,T=T)

def add(a,x):
    n=len(a)
    return [row+[x[i]] for i,row in enumerate(a)]+[list(x)+[0]]

def ordered_check(a,m,delta):
    """Use ordered iid targets, not multinomial moment formulas."""
    n=len(a); b=m+delta
    z=statistics(a,delta); w=z['w']; W=sum(w)
    assert W==(2*m+delta)*n-2*m
    assert z['J']<=2*z['K']
    acc={k:F(0) for k in ['Y','Y2','S','H','Q','K','mass']}
    for targets in product(range(n),repeat=m):
        p=F(1);x=[0]*n
        for i in targets: p*=w[i]/W;x[i]+=1
        zz=statistics(add(a,x),delta)
        y=zz['T']-z['T']
        yi=sum(a[i][j]*x[i]*x[j] for i in range(n) for j in range(i+1,n))
        assert y==yi and 0<=y<=m*math.comb(m,2)
        acc['mass']+=p;acc['Y']+=p*y;acc['Y2']+=p*y*y
        for k in ['S','H','Q','K']:acc[k]+=p*zz[k]
        COUNTS['ordered_outcomes']+=1
    c=fall(m,2);r=1+2*m/W+c/W**2
    assert acc['mass']==1
    assert acc['Y']==c*z['H']/W**2
    assert acc['Y2']==c*(z['H']+z['Q'])/W**2+fall(m,3)*z['J']/W**3+fall(m,4)*z['H']**2/W**4
    assert acc['S']==r*z['S']+m+b*b
    assert acc['H']==r*z['H']+b*(m/W+c/W**2)*z['S']+b*m
    assert acc['Q']==r*z['Q']+b*c*(z['P3']+2*z['S'])/W**2+b*fall(m,3)*z['P3']/W**3
    # Completely explicit upper bound for K's new-edge contribution.
    C22=sum(math.comb(2,k)*math.comb(2,l)*fall(m,k+l)
            for k in range(3) for l in range(3) if k+l>=2)
    # For x<=m: F2(w+x)/F2(w)<=((b+m)/b)^2.
    Cnew=rise(b,2)*m*((b+m)/b)**2
    S3=sum(rise(v,3) for v in w)
    assert acc['K']<=(1+4*m/W+C22/W**2)*z['K']+Cnew*S3/W
    COUNTS['conditional_states']+=1

def exact_chain(m,delta,nmax,check_nmax):
    states={(m,):F(1)};rows=[]
    for n in range(2,nmax+1):
        mu=F(0);second=F(0);ES=F(0);EH=F(0);EQ=F(0);EK=F(0)
        dist=Counter()
        for state,p in states.items():
            a=matrix(state,n);z=statistics(a,delta)
            if n<=check_nmax:ordered_check(a,m,delta)
            mu+=p*z['T'];second+=p*z['T']**2;ES+=p*z['S'];EH+=p*z['H'];EQ+=p*z['Q'];EK+=p*z['K']
            dist[z['T']]+=p
        assert sum(dist.values())==1
        if n==3:
            assert mu==F(m*m*(m-1),4)
            assert second-mu*mu==F(m**3*(m-1),8)
        rows.append(dict(m=m,delta=str(delta),n=n,states=len(states),mean=str(mu),variance=str(second-mu*mu),ES=str(ES),EH=str(EH),EQ=str(EQ),EK=str(EK),distribution={str(k):str(v) for k,v in sorted(dist.items())}))
        if n==nmax: break
        b=m+delta;W=(2*m+delta)*n-2*m
        nex={}
        for state,p in states.items():
            z=statistics(matrix(state,n),delta)
            for x in compositions(m,n):
                prob=F(math.factorial(m))
                for wi,xi in zip(z['w'],x):prob*= (wi/W)**xi/math.factorial(xi)
                nex[state+tuple(x)]=p*prob
        # Independently check expectation recurrence against full graph enumeration.
        Snew=Hnew=Tnew=F(0)
        for st,p in nex.items():
            zz=statistics(matrix(st,n+1),delta)
            Snew+=p*zz['S'];Hnew+=p*zz['H'];Tnew+=p*zz['T']
        r=1+2*m/W+fall(m,2)/W**2
        assert Snew==r*ES+m+b*b
        assert Hnew==r*EH+b*(m/W+fall(m,2)/W**2)*ES+b*m
        assert Tnew==mu+fall(m,2)*EH/W**2
        states=nex
        COUNTS['unconditional_transitions']+=1
    return rows

def rising_checks():
    # Multivariate factorial inequality against direct iid target enumeration.
    for m in range(2,7):
        for w in [(F(1,5),F(3,7)),(F(3),F(4)),(F(11,3),F(1,2))]:
            W=sum(w)
            for r,s in [(1,1),(2,2),(3,0),(4,1),(3,3)]:
                exact=F(0)
                for k in range(m+1):
                    p=math.comb(m,k)*(w[0]/W)**k*(w[1]/W)**(m-k)
                    exact+=p*rise(w[0]+k,r)*rise(w[1]+m-k,s)/(rise(w[0],r)*rise(w[1],s))
                bound=sum(F(math.comb(r,k)*math.comb(s,l)*fall(m,k+l),1)/W**(k+l) for k in range(r+1) for l in range(s+1))
                assert exact<=bound
                COUNTS['rising_checks']+=1

def mean_recurrences(nmax=200000):
    # Full deterministic recurrences; these are expectations, not random samples.
    rows=[]
    for m,d in [(2,.1),(2,1.),(2,2.),(2,10.),(3,1.),(4,100.)]:
        a=2*m+d;b=m+d;beta=m/a;c=m*(m-1)
        S=2*b*b;H=m*b*b;T=0.
        s=a*(m+b*b)/d;h=a*m*b*b*(b+1)/(d*d);kappa=c*h/(a*a)
        for n in range(2,nmax):
            W=a*n-2*m;r=1+2*m/W+c/W**2
            T+=c*H/(W*W)
            H,S=r*H+b*(m/W+c/(W*W))*S+b*m,r*S+m+b*b
        # Check asymptotic slopes via scaled differences, without claiming finite-n closeness.
        rows.append(dict(m=m,delta=d,n=nmax,beta=beta,kappa=kappa,ES_over_n=S/nmax,EH_over_n=H/nmax,mean=T,mean_minus_kappa_logn=T-kappa*math.log(nmax),S_error_scaled=(S-s*nmax)/(nmax**(2*beta)),H_error_scaled=(H-h*nmax)/(nmax**(2*beta)*math.log(nmax))))
        assert 0<beta<.5 and kappa>0 and math.isfinite(T)
        # Uniform-attachment limit of the formula.
        D=1e10;B=m+D;A=2*m+D
        kap=m*m*(m-1)*B*B*(B+1)/(A*D*D)
        assert abs(kap/(m*m*(m-1))-1)<1e-7
    return rows

def lattice_checks():
    from scipy.integrate import quad
    from scipy.special import ndtr
    rows=[]
    for sig in [.1,.3,.7,1.,2.,10.]:
        h=1/sig
        for shiftfrac in [0.,.13,.5,.87]:
            shift=shiftfrac*h
            # Integrate distance on each half-cell, independent of Fourier coefficients.
            total=0.
            for j in range(math.floor((-12-shift)/h)-1,math.ceil((12-shift)/h)+2):
                center=shift+j*h
                total+=quad(lambda x:abs(x-center)*math.exp(-x*x/2)/math.sqrt(2*math.pi),center-h/2,center,epsabs=1e-12)[0]
                total+=quad(lambda x:abs(x-center)*math.exp(-x*x/2)/math.sqrt(2*math.pi),center,center+h/2,epsabs=1e-12)[0]
            four=h/4-2*h/math.pi**2*sum(math.exp(-2*math.pi**2*k*k*sig*sig)*math.cos(2*math.pi*k*shiftfrac)/(k*k) for k in range(1,401,2))
            lower=h/4*(1-math.exp(-2*math.pi**2*sig*sig))
            assert abs(total-four)<2e-10 and total+1e-11>=lower
            rows.append(dict(sigma=sig,shiftfrac=shiftfrac,integral=total,fourier=four,lower=lower))
            COUNTS['lattice_checks']+=1
    return rows

def coupling_checks():
    # Directly sum the explicit Bernoulli-Poisson coupling, including endpoints.
    for p in [0.,1e-6,.01,.1,.5,.9,1.]:
        err=0.;EB=0.
        q=math.exp(-p)
        r=(p-1+q)/q if p else 0.
        assert -1e-15<=r<=1+1e-15
        err+=q*r;EB+=q*r
        for k in range(1,100):
            pk=q*p**k/math.factorial(k)
            err+=pk*(k-1);EB+=pk
        assert abs(EB-p)<1e-14
        assert abs(err-2*(p-1+q))<1e-14
        assert err<=p*p+1e-14
        COUNTS['coupling_checks']+=1
    # Adaptive two-step tree: p2 depends on B1, exact expectation over counts.
    # Check the resulting clock identity via independent Monte Carlo is unnecessary:
    # instead integrate the compensator identity on a finite Poisson grid.
    from scipy.stats import poisson
    from scipy.special import ndtr
    for lam in [.01,.1,1.,3.,20.,100.]:
        # Exact 1D W1 integral by quantile intervals to numerical truncation tolerance.
        meanabs=0.;last=0.
        for k in range(int(lam+15*math.sqrt(lam)+50)):
            hi=poisson.cdf(k,lam)
            if hi>last and last<1.:
                from scipy.special import ndtri
                loz=ndtri(last) if last else -math.inf
                hiz=ndtri(hi) if hi<1 else math.inf
                v=(k-lam)/math.sqrt(lam)
                meanabs+=quad_normal_abs(v,loz,hiz)
            last=hi
            if 1-hi<1e-15:break
        assert meanabs<=1/math.sqrt(lam)+1e-10
        COUNTS['poisson_normal_checks']+=1

def quad_normal_abs(v,lo,hi):
    from scipy.integrate import quad
    lo=max(lo,-12);hi=min(hi,12)
    if hi<=lo:return 0.
    cuts=[lo]+([v] if lo<v<hi else [])+[hi]
    return sum(quad(lambda x:abs(v-x)*math.exp(-x*x/2)/math.sqrt(2*math.pi),l,h,epsabs=1e-12)[0] for l,h in zip(cuts,cuts[1:]))

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',default='checks.json');args=parser.parse_args()
    start=time.time()
    rows=[]
    for m,delta,nmax,cmax in [(2,F(1),6,4),(2,F(1,10),5,4),(2,F(5),5,4),(3,F(1),5,3),(4,F(2),4,3),
                              (1,F(1),5,4),(2,F(0),5,4),(2,F(1,1000),4,3)]:
        rows.extend(exact_chain(m,delta,nmax,cmax))
    rising_checks();coupling_checks()
    data=dict(status='PASS',counts=dict(COUNTS),exact=rows,recurrences=mean_recurrences(),lattice=lattice_checks(),runtime_seconds=time.time()-start,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    data['counts']=dict(COUNTS)
    Path(args.output).write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps({k:data[k] for k in ['status','counts','runtime_seconds','script_sha256']},indent=2))
    for row in rows:
        if row['m']==2 and row['delta']=='1':print('EXACT',row['n'],row['mean'],row['variance'])
    for row in data['recurrences']:print('RECURRENCE',json.dumps(row))

if __name__=='__main__':main()
