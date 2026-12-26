from certificate import read,check,need,nonnegative
from edge import check as edge_check
from tempfile import TemporaryDirectory
from pathlib import Path
from sympy import Poly,symbols

a,b,c=read('examples.json')
d={'A':[1,0,'-175/8',0,'6125/192',0,'-42875/13824'],
   'B':[6,0,'-175/6',0,'1225/96',0],'r':'35/24','k':1,'all_equal':True}
bad=[None,[],{},d,{**a,'other':1},{**a,'all_equal':1},
     {**a,'all_equal':False},{**a,'B':[4,0,5,0]},{**a,'B':[4,0,-5]},
     {**b,'k':'1.01'},{**b,'r':'-4/3'},{**c,'all_equal':True},{**c,'k':'6/5'},
     {**c,'k':0},{**c,'B':c['B'][::-1]},{**c,'A':c['A'][::-1]},
     *[{**a,'A':p} for p in ([],[1,0,1],[True],[1.0,0],[1,'2/0'],[-1,0,1])]]
for record in bad:
    try:check(record)
    except ValueError:continue
    raise ArithmeticError('accepted altered input')
with TemporaryDirectory() as folder:
    p=Path(folder)/'x'
    p.write_text('{"B":0,"B":1}')
    try:read(p)
    except ValueError:pass
    else:raise ArithmeticError('repeated key')
for vals in [(6,453602436,847462),(6,453602430,847462),(8,423197735,100000)]:
    try:edge_check(*vals)
    except ArithmeticError:continue
    raise ArithmeticError('incorrect bracket accepted')
x=symbols('x')
for p in (x**2-1,-x**2,x**3,(x+1)**2*(x-2)**3):need(not nonnegative(Poly(p,x)))
for p in (0,x**2,(x-1)**2*(x*x+1)):need(nonnegative(Poly(p,x)))
print(len(bad)+1,'invalid pole records and 3 wrong brackets rejected')
print('7 tests of real-polynomial sign passed')
