"""Stationary bias estimation. Deterministic checks with no simulation noise."""
from fractions import Fraction as F
from pathlib import Path
import csv
import numpy as np

def drift(x):
    return 4*x/(x*x+25)

def potential(x):
    return x**4+48*x*x

def exact(K,p):
    mass=[F(1)]
    for j in range(K+1):
        x=K*p-j
        a=1-F(1,4*K*K)
        b=(p-F(j,K))/(4*K)
        g=F(1,1+K*K)
        mu=g*(1-g)*b/((1-(1-g)*a)**2+((1-g)*b)**2)
        assert mu==drift(x)
        for coin in (0,1):
            assert a*a+((coin-F(j,K))/(4*K))**2 <=1
        change=((1+mu)*potential(x-1)+(1-mu)*potential(x+1))/2-potential(x)
        assert change==49-10*x*x
        if j<K:
            mass.append(mass[-1]*(1+mu)/(1-drift(x-1)))
    total=sum(mass)
    risk=sum(u*(K*p-j)**2 for j,u in enumerate(mass))/total
    # Independent, telescoping expression for the invariant measure.
    def profile(x):
        num=x*x+25
        for h in range(-2,3):
            num/=((x+h)**2+21)
        return num
    assert all(u*profile(K*p)==profile(K*p-j) for j,u in enumerate(mass))
    assert risk<=F(49,10)
    return risk

def sweep(K, count=2049, noise=0.0):
    x=K*np.linspace(0,1,count)[:,None]-np.arange(K+1)
    # Independent extra dephasing multiplies coherence after a continuation.
    g=1/(1+K*K)
    a=(1-noise)*(1-1/(4*K*K))
    b=(1-noise)*x/(4*K*K)
    mu=g*(1-g)*b/((1-(1-g)*a)**2+((1-g)*b)**2)
    logw=np.cumsum(np.log1p(mu[:,:-1])-np.log1p(-mu[:,1:]),axis=1)
    w=np.exp(np.column_stack([np.zeros(count),logw]))
    w/=w.sum(axis=1)[:,None]
    err=np.max(abs(w[:,:-1]*(1+mu[:,:-1])-w[:,1:]*(1-mu[:,1:])))
    assert err<2e-13
    risk=np.sum(w*x*x,axis=1)/K**2
    if noise==0:
        assert risk.max()<=4.9/K**2+1e-13
    return risk.max(),risk.argmax()/(count-1)

if __name__=='__main__':
    for K in [1,2,3,4,8,16,31,63,127]:
        for v in [F(0),F(1,7),F(1,3),F(1,2),F(5,6),F(1)]:
            exact(K,v)
    print('Exact phase, drift, potential and invariant law: 54 cases passed')
    with (Path(__file__).parent/'stationary.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['dimension','K','dephasing','max_MSE_on_grid','grid_argmax','ideal_upper','classical_lower'])
        for d in [8,16,32,64,128,256,512,1024,2048]:
            k=d//2-1
            for noise in [0.,1/k**2,1e-4,0.01]:
                risk,p=sweep(k,noise=noise)
                out.writerow([d,k,noise,risk,p,4.9/k**2,1/(np.sqrt(6*(d-1))+3)**2])
                if noise==0:
                    print(d, 'sampled maximum %.10g, upper %.10g, classical lower %.10g'%(risk,4.9/k**2,1/(np.sqrt(6*(d-1))+3)**2))
