#!/usr/bin/env python3
"""Exact Gaussian integer / rational check for the signs and factors in 01.

No random or floating point arithmetic. Trials are local algebra tests at tau=h*pi/4.
The Galerkin modes need not satisfy the sufficient large-field condition.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import lcm
import json
from random import Random


@dataclass(frozen=True, slots=True)
class G:
    r: int
    i: int = 0
    def __add__(self, b):
        return G(self.r+b.r, self.i+b.i) if isinstance(b,G) else G(self.r+b,self.i)
    __radd__=__add__
    def __neg__(self): return G(-self.r,-self.i)
    def __sub__(self,b): return self+(-b)
    def __mul__(self,b):
        if isinstance(b,G): return G(self.r*b.r-self.i*b.i,self.r*b.i+self.i*b.r)
        return G(self.r*b,self.i*b)
    __rmul__=__mul__
    def bar(self): return G(self.r,-self.i)


I=G(0,1)
IPOW=(G(1), I, G(-1), -I)
Z=(G(0),)*3
signs=(-1,1)
N=3
K=2

def dot(x,y): return sum(a*b for a,b in zip(x,y))
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def mul(a,x): return tuple(a*b for b in x)
def cross(x,y): return tuple(x[j-2]*y[j-1]-x[j-1]*y[j-2] for j in range(3))
def neg(x): return tuple(-a for a in x)
def bar(x): return tuple(t.bar() for t in x)
def k2(p): return dot(p,p)
def real(z):
    assert z.i==0
    return z.r


def trial(a,nu,eta,h,seed):
    assert min(nu,eta)==1 and (nu+eta)%2==0
    alpha,beta=(nu+eta)//2,(nu-eta)//2
    A=max(map(abs,a))
    phases=lambda s,p:IPOW[(-s*dot(a,p)*h)%4]
    rnd=Random(seed)
    S=tuple(p for p in product(range(-N,N+1),repeat=3) if 0<k2(p)<=N*N)
    SL=set(S)
    L=lcm(*(k2(p) for p in S))
    X={}
    for p in S:
        if p<=neg(p): continue
        for s in signs:
            x=cross(p,tuple(G(rnd.randint(-2,2),rnd.randint(-2,2)) for _ in range(3)))
            assert dot(x,p)==G(0)
            X[s,p]=x
            X[s,neg(p)]=bar(x)
    # Direct projected ODE. Differentiate the H^1 norm from this ODE,
    # independently of the integrated-by-parts triple product.
    adv={(s,k):Z for s in signs for k in S}
    triples=[]
    for p,q in product(S,S):
        k=add(p,q)
        if k not in SL: continue
        triples.append((p,q,neg(k)))
        for s in signs:
            term=mul(I*phases(s,p)*dot(X[-s,p],q),X[s,q])
            adv[s,k]=add(adv[s,k],term)
    dX={}
    en0=en1=di0=di1=y2=z2=G(0)
    for s in signs:
        for k in S:
            x=X[s,k]
            y=mul(phases(s,k),X[-s,k])
            diff=mul(k2(k),add(mul(alpha,x),mul(beta,y)))
            vv=adv[s,k]
            # dX stores L times the true time derivative (L is the lcm).
            deriv=add(mul(-L,add(diff,vv)),mul((L//k2(k))*dot(k,vv),k))
            assert dot(k,deriv)==G(0)
            dX[s,k]=deriv
            en0+=dot(bar(x),deriv)
            en1+=k2(k)*dot(bar(x),deriv)
            di0+=dot(bar(x),diff)
            di1+=k2(k)*dot(bar(x),diff)
            y2+=k2(k)*dot(bar(x),x)
            z2+=k2(k)**2*dot(bar(x),x)
    assert en0+L*di0==G(0)
    assert real(z2)<=real(di1)<=max(nu,eta)*real(z2)
    assert real(y2)<=real(di0)<=max(nu,eta)*real(y2)
    assert all(bar(dX[s,k])==dX[s,neg(k)] for s in signs for k in S)
    # The three disjoint regions in the energy decomposition.
    out=near=high=G(0)
    q0=r0=G(0)
    nout=nnear=nhigh=0
    # Exact interpolation of phase and amplitude first variations.
    # A degree <=4 polynomial P has P'(0)=(P(-2)-8P(-1)+8P(1)-P(2))/12.
    weights={-2:1,-1:-8,1:8,2:-1}
    dq=G(0)
    for p,q,r in triples:
        for s in signs:
            kappa=-2*s*dot(a,p)
            phase=phases(s,p)
            C0=-I*dot(p,r)*phase
            v,w,z=X[-s,p],X[s,q],X[s,r]
            c=C0*dot(q,v)*dot(w,z)
            if max(k2(p),k2(q),k2(r))>K*K:
                high+=c
                nhigh+=1
            elif abs(kappa)<A:
                near+=c
                nnear+=1
            else:
                out+=c
                nout+=1
                inverse=-I*F(1,kappa)
                q0+=inverse*c
                dv,dw,dz=dX[-s,p],dX[s,q],dX[s,r]
                dc=C0*(dot(q,dv)*dot(w,z)+dot(q,v)*(dot(dw,z)+dot(w,dz)))
                r0+=inverse*dc*F(1,L)
                for j,wt in weights.items():
                    vv=add(v,mul(j,dv))
                    ww=add(w,mul(j,dw))
                    zz=add(z,mul(j,dz))
                    expr=C0*(G(1)+I*kappa*L*j)*dot(q,vv)*dot(ww,zz)
                    dq+=wt*expr*inverse*F(1,12*L)
    assert en1+L*(di1+out+near+high)==G(0)
    assert dq==out+r0
    assert en1+L*(di1+dq+near+high-r0)==G(0)
    assert all(real(t)!=0 for t in (out,near,high,q0,dq,r0))
    return dict(a=a,nu=nu,eta=eta,tau_over_pi=str(F(h,4)),seed=seed,modes=len(S),
                signed_triples=[nnear,nout,nhigh],Y_squared=real(y2),Z_squared=real(z2),
                half_gradient_energy_derivative=str(F(real(en1),L)),D1=real(di1),
                T_near=real(near),T_out=real(out),T_high=real(high),
                Q=str(real(q0)),Qprime=str(real(dq)),R=str(real(r0)),
                residuals=dict(energy=str(real(en0+L*di0)),
                               gradient=str(real(en1+L*(di1+out+near+high))),
                               normal_form=str(real(dq-out-r0)),
                               corrected_energy=str(real(en1+L*(di1+dq+near+high-r0)))))


if __name__=="__main__":
    if not __debug__: raise SystemExit("Run without -O to keep all assertions enabled.")
    cases=[((3,5,11),3,1,1,729),((0,0,23),1,1,0,83),((12,6,1),1,5,3,415)]
    print(json.dumps(dict(galerkin_radius=N,cutoff=K,cases=[trial(*case) for case in cases]),indent=2))

