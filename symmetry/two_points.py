"""Independent lower bounds from main.tex only. No witness reader and no optimization.
python3 -IBS two_points.py paper/main.tex
This checks arithmetic subject to the bounds of the paper. See the companion note."""
import sys,hashlib,re
from fractions import Fraction as F
from pathlib import Path
def require(b):
    if not b: raise ArithmeticError('unexpected statement or failed comparison')
raw=Path(sys.argv[1]).read_bytes()
require(hashlib.sha256(raw).hexdigest()=='7e807f0c85ba4036c0669e21ea6e776aa1e097e8cba9a20c05bdf53e51b64c4e')
lines=raw.decode().splitlines()
def vals(s):
    return [F(x)*F(10)**int(y) for x,y in re.findall(r'(\d+(?:\.\d+)?)\s*\\times\s*10\^\{(-\d+)\}',s)]
errors=vals(next(t for t in lines if 'Pointwise distance.' in t))
require(errors==[F('2.69e-10'),F('1.01e-8'),F('8.85e-9')])
rows=[t for t in lines if 'mode remainder' in t and 'with leading harmonics' in t]
require(len(rows)==3)
require(F(11,20)**2>F(8,27))
for i,row in enumerate(rows):
    leading,tail=row.split('with leading harmonics ')[1].split('-mode remainder')
    terms=vals(leading)
    w=vals(tail.split('There is')[0])[0]
    require(w==[F('1.21e-7'),F('4.82e-7'),F('2.99e-7')][i])
    e=errors[i]
    budget=w*F(11,20)+e
    if i==2:
        t,a,b,side=terms
        budget+=side
        # Pair along phi through (pi/14,5pi/14), cos(d)=3/10.
        require(F(9539,10000)**2<F(91,100))
        exhibited=(a+F(3,5)*b)*F(9539,10000)
        outside=t-a-b-budget
        candidate=a+b+budget
    else:
        a,b=terms
        # Pair (0,0) and (-pi/7,2pi/7) along the line 2 theta+phi=0.
        exhibited=b
        outside=a-b-budget
        candidate=b+budget
    lower=min(outside,exhibited-budget)
    require(outside>exhibited-budget>0)
    require(lower>[64000,3300,11000][i]*e)
    print('case',i+1,'uniform gap exceeds',str((lower*10**12)//1)+'/10^12','error multiples at least',lower//e)
    require(lower<candidate)
