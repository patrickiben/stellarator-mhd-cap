"""Exact bounds on uniform log-radius distance to continuous angular symmetry.
Python 3.10+ standard library. Run with the archived v1.1 tar.gz, or a public_kit/
directory. The analytic and certified radius inputs of the paper are premises.
Nothing from the verification kit is executed. No stored result is read."""
from fractions import Fraction as Q
from pathlib import Path
import tarfile, hashlib, sys
from math import isqrt

def check(t,msg):
    if not t: raise ValueError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
names=['straight_1e4','straight_2e4','curved_1e4']
files=['scratch/witness_'+n+'.txt' for n in names]
pinhash=['879031b27b40a949e1c7edf3712192881cacb9876ef69d43cbbc6238c6897c75',
         'bd54d0ebe56303282dfa796954db01bcbb619d8776545040e3a4ae8aa62af073',
         '413410a466908e92c65794619d440c24138ba286e721554d1d9cdc9a639c02de']
def take(p):
    if p.is_dir(): return {f:(p/f).read_bytes() for f in files}
    check(sha(p.read_bytes())=='ee532f091f8c3af7bb8fa8c597ba7a66257e90c88cc6f8a9a4854de50409eef1','unexpected archive')
    with tarfile.open(p,'r:gz') as t:
        return {f:t.extractfile('stellarator_cap_kit_v1.1/'+f).read() for f in files}
def case(data,i):
    b=data[files[i]]
    rows=b.decode('ascii').splitlines()
    prm=['1/10000 1/10000 0 0','1/5000 1/5000 0 0','1/10000 1/10000 1/10000 1'][i]
    check(rows[0]=='PARAMS 1 2 2 1/2 2 2 '+prm,'configuration')
    n=(12,12,30)[i]
    check(rows[1]=='ETA_COUNT '+str(n) and rows[n+2].startswith('HP_COUNT '),'mode count')
    co={}
    for row in rows[2:2+n]:
        a,b1,v=row.split()
        k=(int(a),int(b1))
        check(k not in co and (k[1]>0 or (k[1]==0 and k[0]>0)),'duplicate or wrong frequency')
        co[k]=Q(v)
    check(sha(b)==pinhash[i],'wrong input bytes')
    return co

def root(q):
    den=10**24
    j=isqrt((q.numerator*den**2)//q.denominator)
    check((Q(j,den)**2<=q<Q(j+1,den)**2),'sqrt')
    return Q(j,den),Q(j+1,den)

def torus(a,b):
    # Exact maximum of (a+2bc) sqrt(1-c^2), 0<=c<=1.
    # First bracket the positive critical point via the sign of the derivative.
    l,u=Q(0),Q(1)
    for _ in range(96):
        m=(l+u)/2
        if 2*b-a*m-4*b*m*m>0: l=m
        else: u=m
    lo=(a+2*b*l)*root(1-u*u)[0]
    hi=(a+2*b*u)*root(1-l*l)[1]
    # Independent exact check of the maximizing root and an explicit near-maximum.
    check((a+8*b*l)**2<=a*a+32*b*b<=(a+8*b*u)**2,'discriminant')
    t=Q(3,10)
    check(lo**2>=(a+2*b*t)**2*(1-t*t) and hi<=a+b,'trial separation')
    return lo,hi

def solve(data,i):
    co=case(data,i)
    rad=Q(('2e-11','7.5e-10','7e-10')[i])
    cmin=Q('0.043066' if i==2 else '0.040558')
    err=Q(('2.69e-10','1.01e-8','8.85e-9')[i])
    check(Q(8,27)*rad**2 <= (err*cmin)**2,'E to uniform')
    # Full real cosine amplitudes. No complex-exponential factor.
    a=co.pop((2,1)); b=co.pop((-3,2))
    check(a>b>0,'principal coefficients')
    if i==2:
        lead=co.pop((1,0))
        lo,hi=torus(a,b)
        best='theta'
    else:
        lead=a
        lo=hi=b
        best='2 theta + phi'
    # Contributions from every other cosine, including modes in the chosen line.
    delta=err+sum(abs(z) for z in co.values())
    check(hi+delta<lead-delta,'incompatible direction could compete')
    check(lo>delta,'unresolved symmetry')
    return lo-delta,hi+delta,lead-delta,err,best,delta
def out(x,up=False):
    scale=10**14
    j=-((-x*scale)//1) if up else (x*scale)//1
    return f'{j//scale}.{j%scale:014d}'
def test(data):
    for label in ('absent','truncated','wrong wall','changed constant','duplicate mode','half amplitude'):
        wrong=data.copy(); f=files[2]; b=wrong[f]
        if label=='absent':del wrong[f]
        elif label=='truncated':wrong[f]=b[:70]
        elif label=='wrong wall':wrong[f]=data[files[0]]
        elif label=='changed constant':wrong[f]=b.replace(b'2.136294',b'2.136293',1)
        elif label=='duplicate mode':wrong[f]=b.replace(b'\n2 0 ',b'\n1 0 ',1)
        else:wrong[f]=b.replace(b'9.34909250491706468e-05',b'4.67454625245853234e-05',1)
        try:solve(wrong,2)
        except (ValueError,IndexError,KeyError) as exc:print('Rejected',label,str(exc))
        else:raise AssertionError(label)
if __name__=='__main__':
    data=take(Path(sys.argv[1]))
    for i,name in enumerate(names):
        l,h,other,err,best,d=solve(data,i)
        print(name,'best variable',best,'distance',out(l),out(h,True),'other directions >=',out(other),'ratio floor',l//err,'residual <=',out(d,True))
    test(data)
