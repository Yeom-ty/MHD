"""Check Landreman orbit chart identities by exact rational reduction with SymPy.
Use independent variables L, u, v and tangent-half-angle t. The relation
v**2 = L**2 - L**4 - u**2 accounts for L=L(u,v)."""
import sympy as sp
u,v,l,t,e=sp.symbols('u v l t e')
c,s=(1-t*t)/(1+t*t),2*t/(1+t*t)
C,S=c*c-s*s,2*c*s
gamma=2*l*l-1
R=sp.Matrix([l*c+(u*c+v*s)/l,l*s+(v*c-u*s)/l,v*C-u*S])
metric=sp.diag(1+e,1-e,1)
du=lambda A:A.diff(u)-u*A.diff(l)/(l*gamma)
dv=lambda A:A.diff(v)-v*A.diff(l)/(l*gamma)
dt=lambda A:(1+t*t)*A.diff(t)/2


def proof(expr,name):
    num,den=sp.cancel(expr).as_numer_denom()
    rel=v*v+u*u-l*l+l**4
    assert sp.rem(num,rel,v)==0, (name,num,den)
    print('PASS',name)


A,B,H=map(lambda f:f(R),(du,dv,dt))
for i,x in enumerate(dt(H)+sp.diag(1,1,4)*R):
    proof(x,'harmonic acceleration '+str(i))
proof(sp.Matrix.hstack(A,B,H).det()+1,'oriented Jacobian before stretch')
proof((H.dot(metric*H)+R.dot(metric*sp.diag(1,1,4)*R))/2-(1+2*e*u+2*(u*u+v*v)),'total energy')
k=du(H).dot(metric*B)-dv(H).dot(metric*A)
proof(k+2+2/gamma-2*e*u/(l*l*gamma),'transverse curvature k')
proof(dt(H).dot(metric*A)-du(H).dot(metric*H)+2*e+4*u,'pressure along u')
proof(dt(H).dot(metric*B)-dv(H).dot(metric*H)+4*v,'pressure along v')
p,q=sp.symbols('p q')
a=l*l+p
d2=a*a+q*q
ap=q*(2*p/gamma-1)/(l*l*(1+2*p))
aq=(l*l-p)/(l*l*gamma)
for y,label in [(q*(2*p/gamma-1)/d2-ap,'arg_p'),((a+2*q*q/gamma)/d2-aq,'arg_q')]:
    proof(y.subs({p:u,q:v}),label)
