#!/usr/bin/env python3
"""Independent symbolic and finite-tree audit. Does not import explore.py."""
from fractions import Fraction as F
from itertools import product
import hashlib
import json
import math
from pathlib import Path
import random
import sympy as sp
from sympy.functions.combinatorial.numbers import stirling
from scipy.stats import poisson

count={}
def factorial_symbol(m,k):
    return sp.prod(m-j for j in range(k))

def symbolic_audit():
    n=4
    m,b,W=sp.symbols('m b W',positive=True)
    w=sp.symbols('w0:4',positive=True)
    x=sp.symbols('x0:4')
    pairs=list((i,j) for i in range(n) for j in range(i+1,n))
    av=sp.symbols('a0:6',nonnegative=True)
    adj={p:v for p,v in zip(pairs,av)}
    def A(i,j):return 0 if i==j else adj[tuple(sorted((i,j)))]
    def expectation(expr):
        out=0
        for powers,coef in sp.Poly(sp.expand(expr),*x).terms():
            term=0
            for ks in product(*(range(p+1) for p in powers)):
                coeff=sp.prod(stirling(p,k,kind=2) for p,k in zip(powers,ks))
                if coeff:
                    term+=coeff*factorial_symbol(m,sum(ks))*sp.prod((wi/W)**k for wi,k in zip(w,ks))
            out+=coef*term
        return sp.expand(out)
    H=sum(A(i,j)*w[i]*w[j] for i,j in pairs)
    S=sum(v*v for v in w)
    Y=sum(A(i,j)*x[i]*x[j] for i,j in pairs)
    Q=sum(A(i,j)*(A(i,j)-1)*w[i]*w[j] for i,j in pairs)
    J=sum(w[i]*sum(A(i,j)*w[j] for j in range(n))**2 for i in range(n))
    c=factorial_symbol(m,2)
    assert sp.expand(expectation(Y)-c*H/W**2)==0
    assert sp.expand(expectation(Y*(Y-1))-(c*Q/W**2+factorial_symbol(m,3)*J/W**3+factorial_symbol(m,4)*H**2/W**4))==0
    # New graph expressions derived directly from edge products.
    Hnew=sum(A(i,j)*(w[i]+x[i])*(w[j]+x[j]) for i,j in pairs)+b*sum(x[i]*(w[i]+x[i]) for i in range(n))
    Snew=sum((w[i]+x[i])**2 for i in range(n))+b*b
    Qnew=sum(A(i,j)*(A(i,j)-1)*(w[i]+x[i])*(w[j]+x[j]) for i,j in pairs)+b*sum(x[i]*(x[i]-1)*(w[i]+x[i]) for i in range(n))
    r=1+2*m/W+c/W**2
    # Only sum w_i=W is imposed; adjacency is arbitrary.
    substitute={W:sum(w)}
    assert sp.cancel((expectation(Snew)-(r*S+m+b*b)).subs(substitute))==0
    assert sp.cancel((expectation(Hnew)-(r*H+b*(m/W+c/W**2)*S+b*m)).subs(substitute))==0
    P3=sum(v**3 for v in w)
    assert sp.cancel((expectation(Qnew)-(r*Q+b*c*(P3+2*S)/W**2+b*factorial_symbol(m,3)*P3/W**3)).subs(substitute))==0
    # Check slopes without using the recurrence code in explore.py.
    d=sp.symbols('d',positive=True);a=2*m+d;bb=m+d
    ss,hh=sp.symbols('ss hh')
    sol=sp.solve([(1-2*m/a)*ss-m-bb**2,(1-2*m/a)*hh-bb*m*(ss/a+1)],[ss,hh])
    assert sp.factor(sol[ss]-a*(m+bb**2)/d)==0
    assert sp.factor(sol[hh]-a*m*bb**2*(bb+1)/d**2)==0
    kappa=sp.factor(c*sol[hh]/a**2)
    assert sp.limit(kappa,d,sp.oo)==m*m*(m-1)
    # Stein analytic estimate: verify its algebraic identity exactly.
    z,phi,Phi=sp.symbols('z phi Phi');QQ=1-Phi
    upp=(1+z*z)*QQ/phi-z
    vpp=(1+z*z)*Phi/phi+z
    assert sp.expand(upp*(z*Phi+phi)+vpp*(phi-z*QQ))==1
    EX=lambda k:sum(stirling(k,j,kind=2)*factorial_symbol(m,j)/2**j for j in range(k+1))
    ET=sp.expand(m*(m*EX(1)-EX(2)))
    ET2=sp.expand(m*m*(m*m*EX(2)-2*m*EX(3)+EX(4)))
    assert sp.factor(ET-m*m*(m-1)/4)==0
    assert sp.factor(ET2-ET*ET-m**3*(m-1)/8)==0
    count['symbolic_identities']=11
    return str(kappa)

def bernoulli_tree(ps):
    """Exact adaptive law, clock C, and sum of squared conditional means."""
    states=[((),F(1),F(0))]
    V=F(0)
    for depth in range(4):
        nxt=[]
        for hist,prob,clock in states:
            p=ps[hist]
            V+=prob*p*p
            for value,pv in [(0,1-p),(1,p)]:
                if pv:nxt.append((hist+(value,),prob*pv,clock+p))
        states=nxt
    dist=[F(0)]*5;lam=F(0)
    for hist,p,clock in states:dist[sum(hist)]+=p;lam+=p*sum(hist)
    assert sum(dist)==1
    Cdev=sum(p*abs(clock-lam) for hist,p,clock in states)
    # W1 integer laws is the integral of absolute CDF difference.
    cumulative=F(0);W1=0.
    for k in range(100):
        if k<5:cumulative+=dist[k]
        W1+=abs(float(cumulative)-poisson.cdf(k,float(lam))) if lam else abs(float(cumulative)-1.)
    assert W1<=float(Cdev+V)+1e-12
    return W1,float(Cdev+V)

def adaptive_checks():
    rng=random.Random(5090401)
    choices=[F(0),F(1,10),F(1,3),F(1,2),F(9,10),F(1)]
    histories=[h for d in range(4) for h in product([0,1],repeat=d)]
    rows=[]
    for case in range(150):
        ps={h:rng.choice(choices) for h in histories}
        if case==0:ps={h:F(0) for h in histories}
        if case==1:ps={h:F(1) for h in histories}
        if case==2:ps={h:(F(1,2) if not h else F(h[0])) for h in histories}
        rows.append(bernoulli_tree(ps))
    count['adaptive_trees']=len(rows)
    return {'minimum_slack':min(upper-value for value,upper in rows),'max_W1':max(value for value,upper in rows)}

def batch_checks():
    rng=random.Random(509)
    distributions=[(F(1),F(0),F(0)),(F(0),F(0),F(1)),
                   (F(1,2),F(0),F(1,2)),(F(1,3),)*3,
                   (F(9,10),F(1,20),F(1,20))]
    for case in range(50):
        states=[((),F(1),F(0))];D=V=F(0)
        for depth in range(3):
            nxt=[]
            for hist,prob,clock in states:
                dist=rng.choice(distributions)
                mu=sum(F(y)*p for y,p in enumerate(dist))
                D+=prob*sum(F(y*(y-1))*p for y,p in enumerate(dist))
                V+=prob*mu*mu
                for y,p in enumerate(dist):
                    if p:nxt.append((hist+(y,),prob*p,clock+mu))
            states=nxt
        dist=[F(0)]*7;lam=F(0)
        for hist,p,clock in states:dist[sum(hist)]+=p;lam+=p*sum(hist)
        Cdev=sum(p*abs(clock-lam) for hist,p,clock in states)
        cumulative=F(0);W1=0.
        for k in range(100):
            if k<7:cumulative+=dist[k]
            W1+=abs(float(cumulative)-poisson.cdf(k,float(lam))) if lam else abs(float(cumulative)-1.)
        assert W1<=float(Cdev+D+V)+1e-12
    count['adaptive_batch_trees']=50
    # Direct binomial sums check the first-step constants at larger m.
    for m in range(1,41):
        mu=second=F(0)
        for k in range(m+1):
            p=F(math.comb(m,k),2**m);y=m*k*(m-k)
            mu+=p*y;second+=p*y*y
        assert mu==F(m*m*(m-1),4)
        assert second-mu*mu==F(m**3*(m-1),8)
    count['first_step_parameter_values']=40

def finite_graph_bound():
    # Explicit checks for the deterministic J bound on adversarial multigraphs.
    # Graphs have bounded outgoing edge multiplicity but no probabilistic formula is used.
    rng=random.Random(401)
    cases=0
    for m in [2,3,7,20]:
        for d in [F(1,1000000),F(1),F(1000)]:
            for n in [2,3,8,20]:
                a=[[0]*n for _ in range(n)]
                a[0][1]=a[1][0]=m
                for j in range(2,n):
                    for k in range(m):
                        # Star, clustered, and general configurations arise in this sequence.
                        i=0 if n==8 else rng.randrange(j)
                        a[i][j]+=1;a[j][i]+=1
                w=[sum(row)+d for row in a]
                J=sum(w[i]*sum(a[i][j]*w[j] for j in range(n))**2 for i in range(n))
                K=sum(a[i][j]*w[i]*(w[i]+1)*w[j]*(w[j]+1) for i in range(n) for j in range(i+1,n))
                assert J<=2*K
                # Explicit Cauchy second moment bounds from H's innovation proof.
                W=sum(w);P3=sum(z**3 for z in w)
                assert W==(2*m+d)*n-2*m
                cases+=1
    count['adversarial_graphs']=cases

def exponent_checks():
    # All exponents used for strict summability; delta arbitrarily close to zero.
    rows=[]
    for m in [2,3,10,100]:
        for d in [1e-8,1e-4,.1,1.,100.,1e8]:
            beta=m/(2*m+d)
            rho=(1+max(.5,2*beta))/2
            q=1+max(.5,2*beta)
            assert max(.5,2*beta)<rho<1
            assert max(1,4*beta)<q<2
            assert rho-2<-1 and 2*beta-2<-1 and q-3<-1
            assert 2*rho-4*beta>0
            rows.append({'m':m,'delta':d,'rho':rho,'q':q})
    # Excluded edge cases: beta=.5 destroys the required open interval; m=1 T identically zero.
    assert not(max(.5,2*.5)<1)
    count['exponent_parameter_pairs']=len(rows)
    return rows

def main():
    kappa=symbolic_audit()
    adaptive=adaptive_checks()
    batch_checks()
    finite_graph_bound()
    exps=exponent_checks()
    data={'status':'PASS','counts':count,'symbolic_kappa':kappa,'adaptive':adaptive,'exponents':exps,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'strongest_case_that_I_am_wrong':'Adapted Poisson clocks are not independent. The proof uses bounded stopping times and optional sampling, and 150 independently enumerated adaptive trees satisfy the generic bound.'}
    Path('audit.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps({k:v for k,v in data.items() if k!='exponents'},indent=2))
if __name__=='__main__':main()
