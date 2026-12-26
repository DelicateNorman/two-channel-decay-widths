"""Certified root and first correction of the one-channel edge equation."""
from flint import arb as R, acb as C, ctx

ctx.prec=144
def need(ok):
    if not ok:raise ArithmeticError('inconclusive enclosure')

def moment(b,k):
    def f(u,analytic):
        return (u if k else 1)*(-b*u).exp()*(u-1).rgamma()
    I=sum(C.integral(f,w,v,abs_tol=R('1e-29'),rel_tol=R('1e-29'))
          for w,v in [(0,1),(1,2),(2,4),(4,8),(8,16),(16,32),(32,48)])
    need(I.imag.contains(0))
    # Gamma(u-1) >= exp(-2) for u >= 48, by restricting to [1,2].
    tail=(R(2)-48*b).exp()*(48/b+1/(b*b))
    return I.real+R(0,tail.upper())

lo=R('1.41949744627222884371')
hi=R('1.41949744627222884372')
p=moment(lo,0)
q=moment(hi,0)
need(p>0 and q<0)
print('root endpoint signs',p.str(6),q.str(6))
b=lo.union(hi)
d=moment(lo,1)
# The derivative on the bracket is bounded by integration of u^2 exp(-u)
# times a uniform bound on the reciprocal gamma function.
# On [0,1], use 1/Gamma(u-1)=u(u-1)/Gamma(u+1).
# On [1,2], use (u-1)/Gamma(u), and on [2,infinity] use Gamma(u-1).
# In all denominators the argument is at least one, hence Gamma >= exp(-2).
d+=R(0,(2*R(2).exp()*(hi-lo)).upper())
need(d>0)
v=R.pi()**2/(24*d)
print('one-channel offset',b.str(18))
print('alternating upper bound',(b-R(2).log()).str(17))
print('one-channel correction',v.str(16))
need(R('2.75888788212230')<v<R('2.75888788212231'))
