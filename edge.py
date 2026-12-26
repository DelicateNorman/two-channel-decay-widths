"""Integer sign and interval tests for finite one-channel widths."""
from functools import lru_cache
from math import comb
from flint import fmpz_poly as Z

# n, lower numerator in units 10^-9, near-edge test point in units 10^-6
samples=[(6,453602435,847462),(8,423197735,872867),(16,361702103,912889),
         (32,314279209,936339),(64,277228802,951317),(128,247700552,961512)]
D=10**9
M=10**6

def need(ok):
    if not ok:raise ArithmeticError('uncertified edge bracket')

@lru_cache(None)
def sec(k):
    if k==0:return 1
    return sum((-1)**(r+1)*comb(k,2*r)*sec(k-2*r) for r in range(1,k//2+1))

def poly(n,a):
    # D^n f(e-t/M) with argument t, and a/D for the width.
    Q=Z([1])
    for r in range(n):Q*=Z([r,-1])
    return Z([sum(Q[k+j]*comb(k+j,k)*sec(j)*a**j*D**(n-k-j)
                  for j in range(0,n-k+1,2))*(D//M)**k for k in range(n+1)])

def positive(f,l,r,depth=0):
    # (1+y)^n f((l+r y)/(1+y)) on y>=0.
    z=Z([l,r]);u=Z([1,1])
    v=Z([f.leading_coefficient()]);w=Z([1])
    for j in range(f.degree()-1,-1,-1):
        w*=u
        v=v*z+w*f[j]
    if v.degree()==f.degree() and all(a>0 for a in v.coeffs()):return 1
    m=(l+r)//2
    need(l<m<r and depth<32)
    return positive(f,l,m,depth+1)+positive(f,m,r,depth+1)

def check(n,a,p):
    need(n%2==0 and 0<p<3*M//2 and a>0)
    f=poly(n,a)
    need(f(0)>0 and f(p)<0)
    for j in range(2,n//2+1):
        need((-1)**j*f(j*M-M//2)>0)
    g=poly(n,a+1)
    k=positive(g,0,p)+positive(g,p,3*M//2)
    print(n,'one-channel bracket',a,a+1,'units 1e-9, positive intervals',k)

if __name__=='__main__':
    for row in samples:check(*row)
