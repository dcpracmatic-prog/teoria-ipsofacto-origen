"""Dimensionless exploratory action for two independent scalar substrates."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class Params:
    z_e: float = 1.0
    r_e: float = 0.2
    u_e: float = 1.0
    z_i: float = 1.0
    r_i: float = 0.2
    u_i: float = 1.0
    z_q: float = 1.0
    lam_q: float = 1.0
    q0: float = 1.0
    z_a: float = 1.0
    mu_a: float = 0.5
    a: float = 0.5
    g: float = 0.05
    sigma: float = 1.0

    def validate(self):
        vals=np.array(list(self.__dict__.values()),dtype=float)
        if not np.all(np.isfinite(vals)): raise ValueError('all parameters must be finite')
        if min(self.z_e,self.u_e,self.z_i,self.u_i,self.z_q,self.lam_q,self.z_a,self.mu_a,self.q0) <= 0:
            raise ValueError('gradient, quartic, q0 and mu coefficients must be positive')
        if self.sigma not in (-1.0,1.0): raise ValueError('sigma must be -1 or +1')

def laplacian_periodic(x):
    x=np.asarray(x,dtype=float)
    return 2*x-np.roll(x,1)-np.roll(x,-1)

def action(fields, p: Params=Params()):
    p.validate(); E,I,q,A=_unpack(fields)
    grad=lambda x: np.roll(x,-1)-x
    density=(0.5*p.z_e*grad(E)**2+0.5*p.r_e*E**2+0.25*p.u_e*E**4
      +0.5*p.z_i*grad(I)**2+0.5*p.r_i*I**2+0.25*p.u_i*I**4
      +0.5*p.z_q*grad(q)**2+0.25*p.lam_q*(q*q-p.q0*p.q0)**2
      +0.5*p.z_a*grad(A)**2+0.5*p.mu_a**2*(A+p.a*q*q/(p.q0*p.q0))**2
      +p.g*p.sigma*q*E*I*I)
    return float(np.sum(density))

def gradient(fields, p: Params=Params()):
    p.validate(); E,I,q,A=_unpack(fields)
    dE=p.z_e*laplacian_periodic(E)+p.r_e*E+p.u_e*E**3+p.g*p.sigma*q*I**2
    dI=p.z_i*laplacian_periodic(I)+p.r_i*I+p.u_i*I**3+2*p.g*p.sigma*q*E*I
    dA=p.z_a*laplacian_periodic(A)+p.mu_a**2*(A+p.a*q*q/(p.q0*p.q0))
    dQ=(p.z_q*laplacian_periodic(q)+p.lam_q*q*(q*q-p.q0*p.q0)
        +p.g*p.sigma*E*I**2
        +2*p.mu_a**2*p.a*q/(p.q0*p.q0)*(A+p.a*q*q/(p.q0*p.q0)))
    return np.stack([dE,dI,dQ,dA])

def _unpack(fields):
    x=np.asarray(fields,dtype=float)
    if x.ndim!=2 or x.shape[0]!=4 or x.shape[1]<3 or not np.all(np.isfinite(x)):
        raise ValueError('fields must be finite array with shape (4,N), N>=3')
    return x

def finite_difference_gradient(fields,p:Params=Params(),eps=1e-6):
    x=_unpack(fields).copy(); out=np.zeros_like(x)
    for idx in np.ndindex(x.shape):
        xp=x.copy(); xm=x.copy(); xp[idx]+=eps; xm[idx]-=eps
        out[idx]=(action(xp,p)-action(xm,p))/(2*eps)
    return out

def exchange_fields(fields):
    """Swap E and I only; q,A remain unchanged. Units must be normalized first."""
    x=_unpack(fields).copy(); x[[0,1]]=x[[1,0]]
    return x
