"""Small independent checks of matrix, counting and risk claims. No outside data."""
from pathlib import Path
from itertools import product
import numpy as np
from scipy.linalg import block_diag,expm
from scipy.special import logsumexp
from scipy.optimize import brentq
from math import pi
import csv, sympy as sp
rng=np.random.default_rng(824690)

def gaussian(n):
    return rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))

def test_gibbs():
    # Three recurrent blocks plus a transient state. General perturbing Hamiltonian.
    dims=[(2,2),(2,3),(1,1)]
    d=1+sum(a*b for a,b in dims)
    u=np.linalg.qr(gaussian(d))[0]
    H=gaussian(d); H=(H+H.conj().T)/10
    states=[]
    for a,b in dims:
        g=gaussian(b)
        q=g@g.conj().T
        states.append(q/q.trace())
    def pull(X):return u.conj().T@X@u
    def push(X):return u@X@u.conj().T
    def channel(X,adj=False):
        blocks=[]
        X=pull(X)
        t=0
        for (a,b),q in zip(dims,states):
            Y=X[t:t+a*b,t:t+a*b].reshape(a,b,a,b)
            if adj:
                blocks.append(np.kron(np.einsum('ikjl,lk->ij',Y,q),np.eye(b)))
            else:
                blocks.append(np.kron(np.trace(Y,axis1=1,axis2=3),q))
            t+=a*b
        if not adj:
            blocks[0]+=X[-1,-1]*np.kron(np.eye(2)/2,states[0])
        return push(block_diag(*blocks,0))
    P=push(np.diag([1]*(d-1)+[0]))
    # channel(...,True) is the compressed adjoint, already restricted.
    T=channel(P)/d
    vals,V=np.linalg.eigh(T)
    assert abs(vals[0])<1e-11 and vals[1]>1e-11
    def fun(f):return (V[:,1:]*f(vals[1:]))@V[:,1:].conj().T
    F1=channel(fun(lambda x:1/x),True)
    G=channel(fun(np.log)+H,True)
    rho=T@expm(-G);rho/=rho.trace()
    ref=[]
    t=0
    for (a,b),q in zip(dims,states):
        v=np.linalg.eigvalsh(q)
        S=-np.dot(v,np.log(v))
        # Trace each matrix unit against H independently.
        h=np.zeros((a,a),complex)
        for i,j in product(range(a),repeat=2):
            E=np.zeros((d,d),complex)
            E[t+j*b:t+(j+1)*b,t+i*b:t+(i+1)*b]=q
            h[i,j]=np.trace(H@push(E))
        ref.append(np.kron(expm(S*np.eye(a)-h),q))
        t+=a*b
    direct=push(block_diag(*ref,0));direct/=direct.trace()
    return np.array([np.linalg.norm(F1-d*P),np.linalg.norm(rho-channel(rho)),np.linalg.norm(rho-direct)])

def test_dice():
    # A 3-state absorbing chain with two parameters. Compare determinant
    # sign polynomial against direct evolution summed over geometric time.
    u,v,z=sp.symbols('u v z')
    M=sp.Matrix([[1-u,0,0],[u*(1-v),1,0],[u*v,0,1]])
    A=sp.eye(3)-(1-z)*M
    col=sp.Matrix([1,0,0]); row=sp.Matrix([[0,0,1]])
    B=A.row_join(z*col).col_join((-2*row).row_join(sp.Matrix([[-1]])))
    det=sp.factor(B.det())
    assert sp.cancel(det-z**2*(u*(1-z)*(2*v-1)-z))==0
    # Exercises zero escape probability as well as both strict decisions.
    for p,q,h in product([0,sp.Rational(1,3),1],[0,sp.Rational(1,4),1],[sp.Rational(1,100),sp.Rational(1,16)]):
        a=h*(row*A.subs({u:p,v:q,z:h}).inv()*col)[0]
        assert sp.sign(det.subs({u:p,v:q,z:h}))==sp.sign(2*a-1)
    print('Advice sign determinant: symbolic identity and 18 exact cases passed')

def test_noise():
    # Column convention, one qubit, pauli coordinates. Reset to |+>.
    # Check determinant lemma against the tree sum and derivative bound.
    R=np.array([[.5,0,0,.5],[.5,0,0,-.5]])
    S=np.array([[1,1,1],[0,0,1],[0,0,0],[1,-1,0]],float)
    tests=0
    for a,b,z in product([.1,1.,2.3],[.01,.1,.3],[.05,.4,.95]):
        c,s=np.cos(a),np.sin(a)
        Phi=np.array([[1,0,0,0],[0,c,0,s],[0,0,1,0],[0,-s,0,c]])
        U=np.vstack(((1-b)*R@Phi,[b,0,0,0]))
        def evaluate(z):
            A=np.eye(4)-z*Phi
            H=U@np.linalg.solve(A,S)
            true=sum(H[i,j]*H[j,k]+H[i,k]*H[k,j]+H[i,j]*H[i,k] for i,j,k in [(0,1,2),(1,0,2),(2,0,1)])
            other=sum(np.linalg.det(A-(1-z)*np.delete(S,i,axis=1)@np.delete(U,i,axis=0)) for i in range(3))/((1-z)**2*np.linalg.det(A))
            assert np.isclose(true,other,rtol=1e-10)
            return true
        logder=z*(evaluate(z+1e-6)-evaluate(z-1e-6))/(2e-6*evaluate(z))
        assert -1e-7<=logder<=6*(1+z)/(1-z)
        tests+=1
    print('Noisy memory tree identity and derivative checks:',tests)

def classical():
    outpath=Path(__file__).parent/'classical.csv'
    with outpath.open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['number_of_states','design','epsilon','n_times_grid_max','n_times_midpoint_integral','predicted_asymptotic_constant'])
        for n in [128,512,2048,8192]:
            eps=n**(-.4)
            for k in [0,1]:
                if k:
                    # Invert the regularised semicircle cdf at j/n by bisection.
                    a=0.25+eps
                    def G(t):return (t*np.sqrt(a-t*t)+a*np.arcsin(t/np.sqrt(a)))/2
                    def cdf(x):return (G(x-.5)/G(.5)+1)/2
                else:
                    def cdf(x):return (x*x/2-x**3/3+eps*x)/(1/6+eps)
                u=np.array([0.]+[brentq(lambda x:cdf(x)-i/n,0,1) for i in range(1,n)]+[1.])
                l=np.r_[0.,np.cumsum(np.log1p(-u[:-1])-np.log(u[1:]))]
                P=(np.arange(1024)+.5)/1024
                risks=[]
                for ps in np.array_split(P,32):
                    x=ps[:,None]
                    logm=l+np.log(x/(1-x))*np.arange(n+1)
                    w=np.exp(logm-logsumexp(logm,axis=1)[:,None])
                    risks.extend(n*(w*(u-x)**2).sum(axis=1))
                target=pi*pi/64 if k else 1/6
                out.writerow([n+1,'uniform prior' if k else 'minimax',eps,max(risks),np.mean(risks),target])
                print('Classical scaled risk',n, 'integrated' if k else 'worst grid',np.mean(risks) if k else max(risks),'target',target)

if __name__=='__main__':
    errors=np.max([test_gibbs() for _ in range(16)],axis=0)
    print('Max Frobenius errors, 16 cases (inverse, stationarity, Gibbs):',errors)
    assert max(errors)<1e-7
    test_dice();test_noise();classical()
