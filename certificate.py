"""Exact rank-two pole feasibility for rational A, B and positive scale r."""
import json,sys
from pathlib import Path
from fractions import Fraction as F
from sympy import Poly,QQ,symbols,I,expand,Matrix
x,u,v=symbols('x u v',real=True)

def need(ok):
    if not ok:raise ValueError('invalid or insufficient pole certificate')

def rational(a):
    need(type(a) in (str,int))
    try:q=F(a)
    except (ValueError,ZeroDivisionError):raise ValueError('bad rational')
    return QQ.to_sympy(QQ(q.numerator,q.denominator))

def polynomial(a):
    need(type(a) is list and a)
    return Poly.from_list([rational(z) for z in a],x,domain=QQ)

def read(src):
    def obj(pairs):
        need(len(dict(pairs))==len(pairs))
        return dict(pairs)
    return json.loads(Path(src).read_text(),object_pairs_hook=obj)

def nonnegative(p):
    if p.is_zero:return True
    if p.LC()<0 or p.degree()%2:return False
    return all(k%2==0 or f.count_roots()==0 for f,k in p.sqf_list()[1])

def hurwitz(A,B,r,k):
    z=I*v*(u-k)
    f=A.as_expr().subs(x,z)+I*v*B.as_expr().subs(x,z)
    R=Poly(expand(f*f.conjugate()),v)
    need(all(i[0]%2==0 for i in R.monoms()))
    P=Poly(sum(a*r**(j//2) for (j,),a in R.terms()),u,domain=QQ)
    d=P.degree()
    need(d==2*A.degree() and P.LC()>0)
    c=P.all_coeffs()
    # Strict Routh-Hurwitz leading minors using descending coefficients.
    for m in range(1,d+1):
        H=Matrix(m,m,lambda i,j:c[2*j-i+1] if 0<=2*j-i+1<=d else 0)
        need(H.det(method='domain-ge')>0)

def check(record,verbose=False):
    need(type(record) is dict and set(record)=={'A','B','r','k','all_equal'})
    A=polynomial(record['A']);B=polynomial(record['B'])
    n=A.degree()
    need(3<=n and A.LC()==1 and B.degree()<n)
    r=rational(record['r']);k=rational(record['k'])
    need(r>0 and k>0 and type(record['all_equal']) is bool)
    levels=[(2*j-n+1)*rational('1/2') for j in range(n)]
    Q=Poly(1,x,domain=QQ)
    for e in levels:Q*=Poly(x-e,x,domain=QQ)
    need(all(B(e)/Q.diff()(e)>0 for e in levels))
    delta=r*B*B-4*Q*(Q-A)
    need(nonnegative(delta))
    if record['all_equal']:
        p=Poly(expand((x+I*v*k)**n-A.as_expr()-I*v*B.as_expr()),v)
        need(p.rem(Poly(v*v-r,v,domain=p.domain)).is_zero)
    else:hurwitz(A,B,r,k)
    if verbose:
        print(n,'modes, squared minimum decay','=' if record['all_equal'] else '>',r*k**2)
    return n,r*k*k

if __name__=='__main__':
    cases=read(sys.argv[1] if len(sys.argv)>1 else 'examples.json')
    need(type(cases) is list and cases)
    for case in cases:check(case,True)
