"""High precision checks via reconstructed channel vectors and direct quadrature."""
from mpmath import mp
from pathlib import Path
import json
mp.dps=72
I=mp.j

def need(ok):
    if not ok:raise ArithmeticError('numerical cross-check failed')

def val(a):
    p,_,q=str(a).partition('/')
    return mp.mpf(p)/mp.mpf(q or 1)

def verify(case,n):
    a=mp.sqrt(val(case['r']))
    A,B=[[val(t) for t in case[j]] for j in ['A','B']]
    levels=[j-mp.mpf(n-1)/2 for j in range(n)]
    if n<6:
        R=([16,0,40,0,9] if n==4 else [513,0,1800,0,912,0,256])
        roots=mp.polyroots(R,maxsteps=500,extraprec=50)
        V=mp.matrix(n,2)
        for j,x in enumerate(levels):
            # The argument of one half of the polynomial factorization
            # sets twice the direction angle of each row.
            p=mp.fprod(x-y for y in roots if y.imag>0)
            q=mp.fprod(x-y for y in levels if y!=x)
            v=mp.sqrt(a*mp.polyval(B,x)/q)
            angle=mp.arg(p/q)/2
            V[j,0]=v*mp.cos(angle);V[j,1]=v*mp.sin(angle)
    else:
        cols=[[-123896,21327],[36456,121330],[52813,-25784]]
        V=mp.matrix(cols+[r[::-1] for r in cols[::-1]])/100000
    H=mp.diag(levels)-I*V*V.T
    for j in range(n+1):
        z=I+mp.mpf(j)/2
        error=mp.det(z*mp.eye(n)-H)-mp.polyval(A,z)-I*a*mp.polyval(B,z)
        need(abs(error)<mp.mpf('1e-60'))
    eigs=mp.eig(H,left=False,right=False)
    if n<6:need(max(abs(v+I*a) for v in eigs)<mp.mpf('1e-12'))
    else:need(min(-v.imag for v in eigs)>val('47/40'))
    print(n,'reconstructed widths',mp.nstr(min(-v.imag for v in eigs),12))

def integral(n,a,t):
    # Direct integration on the real line, bypassing the secant polynomial.
    k=mp.pi/(2*a)
    def f(u):
        return mp.fprod((j+u-t) for j in range(n))*mp.sech(k*u)
    return k/mp.pi*mp.quad(f,[-mp.inf,-8,-2,0,2,8,mp.inf])/mp.factorial(n-1)

if __name__=='__main__':
    records=json.loads(Path('examples.json').read_text())
    for n,r in enumerate(records,4):verify(r,n)
    for n,a,t in [(6,453602435,847462),(16,361702103,912889)]:
        vals=[integral(n,mp.mpf(a+i)/10**9,mp.mpf(t)/10**6) for i in (0,1)]
        need(vals[0]<0<vals[1])
        print('normalized edge integral',n,*[mp.nstr(v,7) for v in vals])
