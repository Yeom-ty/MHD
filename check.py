"""Reproduce both original MHD certificates and verify new scalar identities.
This is an exact arithmetic audit, not a Lean kernel check.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as Q
import sys, subprocess
import sympy as s
root=Path(__file__).resolve().parent
orig=root/'original'
for line in (orig/'MANIFEST.sha256').read_text().splitlines():
    digest, name = line.split(maxsplit=1)
    assert sha256((orig/name).read_bytes()).hexdigest()==digest, name
print('Original MHD source files match manifest')
for directory, script, cert in [('mhd_geometry','verify_chart.py','chart.txt'),('mhd_geometry','verify_radius.py','radius.txt'),('mhd_dynamics','check_triad.py','triad_certificate.json')]:
    result=subprocess.check_output([sys.executable, str(orig/directory/script)])
    assert result==(orig/directory/cert).read_bytes(), cert
    print('Byte-identical:', cert)
x=s.symbols('x'); phi=(1-x*x)*(1-x*x/3); f=x*(1-5*x*x/12+x**4/20)
assert s.cancel(-s.diff(phi,x,2)-s.diff(phi,x)/x-s.Rational(16,3)*phi-s.Rational(16,9)*x*x*(1-x*x))==0
assert s.cancel(-x*s.diff(f,x,2)-s.diff(f,x)+f/x-s.Rational(10,3)*x*f-x**4*(17-15*x*x)/90)==0
assert s.diff(f,x).subs(x,1)==0
D,G,t,u,v,Y,Z=s.symbols('D G t u v Y Z')
assert s.expand(4*t*(t*(u*u+v*v)-(D/2*u*u+G*u*v))-((2*t*v-G*u)**2+(4*t*(t-D/2)-G*G)*u*u))==0
assert s.expand(Z*Z/4+36*Y**4-6*Y*Y*Z-(Z/2-6*Y*Y)**2)==0
print('Four scalar polynomial identities: exact')
for row in (orig/'mhd_geometry/radius.txt').read_text().splitlines()[1:5]:
    e,r,T,D,G,L=row.split(); T,D,G=map(Q,(T,D,G)); t=Q(47,100)/T
    assert T>0 and D>=0 and G>=0 and 4*t*(t-D/2)>G*G
    print('Exact positive determinant margin:',e,r,4*t*(t-D/2)-G*G)
print('All exact arithmetic checks passed; Lean build not run.')
