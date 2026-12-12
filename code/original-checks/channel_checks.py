"""Independent full-channel checks for estimation and feedback.

Run with Python 3, numpy 2.3.5 and mpmath 1.3.0. No files or network access
are needed. The examples test the actual update rather than substituting
the stationary distribution given in either paper. Floating point checks
are corroboration only. The sharper risk comparisons are analytical.

For the estimation system, the four entries per site are the mass and
unnormalised X, Y, Z expectations. Dephasing acts on continuation steps.
For parity, the linear system comprises every matrix entry, including
the inactive state, and a trace condition. Cayley phases are used.
"""
import numpy as np, mpmath as mp
from fractions import Fraction as F
# Retain the full linear evolution of a hybrid memory: unnormalised mass, real and imaginary coherence, and z at each site.
def direct(K,p,nu=0,alt=False):
    n=K+1
    g=1/(1+K**2) if not alt else 3/(3+4*K*K)
    a=1-(1 if not alt else 0.25)/(4*K*K)
    M=np.zeros([4*n,4*n])
    for j in range(n):
        h=4*j
        for X,pX in [(0,1-p),(1,p)]:
            b=(X-j/K)/(4*K)
            M[h:h+4,h:h+4]+=pX*(1-g)*np.array([[1,0,0,0],[0,(1-nu)*a,-(1-nu)*b,0],[0,(1-nu)*b,(1-nu)*a,0],[0,0,0,1]])
        for sign in [-1,1]:
            r=4*max(0,min(K,j+sign))
            M[r:r+2,h:h+4]+=g/2*np.array([1,0,sign,0])
    A=M-np.eye(4*n)
    A[(n//2)*4]=0; A[(n//2)*4,::4]=1
    y=np.zeros(4*n);y[(n//2)*4]=1
    rho=np.linalg.solve(A,y)
    assert np.linalg.norm(rho-M@rho,1)<1e-12
    assert np.min(rho[::4]-np.linalg.norm(rho.reshape(n,4)[:,1:],axis=1))>-1e-9
    R=rho[::4]@((np.arange(n)/K-p)**2)
    print('full state',K,p,nu,alt,'risk',R,'resid',np.linalg.norm(rho-M@rho,1))
for nu in [0,1e-4]:direct(127,0.5,nu)
for p in [0.,1/3,1/2,1.]: direct(63,p,0,True)
# Prove strict constants.
print('D=128 comparison',float(F(161,48*63**2)),float(F(1,1155)))
print('D=256 transient universal',(.5-1/127)**2)
# Fresh full trace-constrained Kraus solution including inactive level.
mp.mp.dps=58
m=2;d=2*m;D=d+1;N=2*m*m;r=mp.mpf(1)/256;delta=r/(256*d*N*N)
u=mp.matrix([1/mp.sqrt(d)]*d+[0]);P=mp.diag([1]*d+[0])-u*u.H
fixed_time = []
def full(k):
    B=mp.zeros(D*D)
    def push(V,prob):
        for j in range(D*D):
            a,b=divmod(j,D)
            for l in range(D*D):
                c,h=divmod(l,D)
                B[j,l]+=prob*V[a,c]*mp.conj(V[b,h])
    for x in [0,1]:
        w=mp.mpf(k if x else N-k)/N
        H=[N*x-2*j-1 for j in range(m)]+[2*m*j for j in range(m)]
        V=mp.diag([(1-mp.j*delta*h/2)/(1+mp.j*delta*h/2) for h in H]+[0])
        push(V,w*(1-d*delta))
        push(P*V,w*d*delta)
        S=mp.zeros(D);S[d,:]=u.H
        push(S*V,w*d*delta)
    for j in range(d):
        W=mp.zeros(D);W[j,d]=1
        push(W,delta*r/d)
    W=mp.zeros(D);W[d,d]=1
    push(W,1-delta*r)
    t=mp.matrix([int(i//D==i%D) for i in range(D*D)])
    assert mp.norm(B.H*t-t)<mp.mpf('1e-48')
    rho=mp.lu_solve(mp.eye(D*D)-B+t*t.T,t)
    assert mp.norm(B*rho-rho)<mp.mpf('1e-47')
    # Add occasional resets. Evolve the active readout in the dual channel
    # to test the specified late time against every initial density matrix.
    lam = delta*r/(32*d)
    T = int(mp.ceil(mp.log(8)/lam))
    idle = mp.zeros(D*D,1); idle[D*D-1]=1
    Q = (1-lam)*B+lam*idle*t.T
    y = (Q.H**T)*(t-idle)
    effect = mp.matrix([[y[i*D+j] for j in range(D)] for i in range(D)])
    assert mp.norm(effect-effect.H) < mp.mpf('1e-40')
    good = effect if k%2 else mp.eye(D)-effect
    least = mp.eighe((good+good.H)/2, eigvals_only=True)[0]
    assert least>=mp.mpf('0.75')
    fixed_time.append((T,least))
    return mp.re(1-rho[-1+len(rho)])
v=[full(k) for k in range(9)]
print('Reset channel t',fixed_time[0][0],'minimum success across input weights and initial states',mp.nstr(min(v[1] for v in fixed_time),16))
print('Kraus',mp.nstr(max(v[::2]),18),mp.nstr(min(v[1::2]),18))

assert abs(max(v[::2])-mp.mpf("0.0136194547654717412")) < mp.mpf("1e-18")
assert abs(min(v[1::2])-mp.mpf("0.99977117098640587")) < mp.mpf("1e-18")
upper = F(49, 10*127*127)
c_lower = 1/(np.sqrt(6*255)+3)**2
print('Original comparison at D=256', float(upper), c_lower, 1-float(upper)/c_lower)
assert F(161,48*63**2)<F(1,1155)
# Recompute the retuned counter's drift in exact rational arithmetic.
K=63
g=F(3,4*K*K+3)
for j in range(K+1):
    for p in (F(0),F(1,3),F(1,2),F(5,6),F(1)):
        x=K*p-j
        a=1-F(1,16*K*K)
        b=x/(4*K*K)
        assert a*a+b*b<=1
        mu=g*(1-g)*b/((1-(1-g)*a)**2+((1-g)*b)**2)
        assert mu==3*x/(x*x+F(169,16))
        def V(x):
            return x**4+F(153,8)*x*x
        assert ((1+mu)*V(x-1)+(1-mu)*V(x+1))/2-V(x)==F(161,8)-6*x*x
print("320 rational checks of the retuned drift passed.")
