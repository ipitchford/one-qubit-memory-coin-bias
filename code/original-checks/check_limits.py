"""Regression tests for finite windows, dephasing, decision thresholds and counting.

No experimental data. The finite tests cannot establish an asymptotic claim.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, exp, sqrt, ceil
import numpy as np


def stationary(P, tr):
    A = np.eye(len(P)) - P
    A[0] = tr
    y = np.zeros(len(P)); y[0] = 1
    x = np.linalg.solve(A, y)
    assert np.max(abs(P@x - x)) < 5e-12
    return x


def events():
    # Independent construction of the ordinary noisy channel and the
    # embedded event chain, on three classical labels times a qubit.
    # Coordinates at a label are mass and unnormalised X,Y,Z.
    K = 2
    n, g = 4*(K+1), .25
    trace = np.tile([1., 0, 0, 0], K+1)
    errors = []
    for p, nu, b in product([0,.25,.43,.75,1],[0,.0001,.2,1],[.01,.15]):
        A = np.zeros((n,n))
        ideal = np.zeros_like(A)
        prep, rows = [], []
        def event(j, v, row):
            u = np.zeros(n); u[4*j:4*j+4] = v
            prep.append(u); rows.append(row)
        for j in range(K+1):
            J = slice(4*j,4*j+4)
            for X, weight in ((1,p),(0,1-p)):
                h = (X-j/K)/(4*K)
                a = 1-1/(4*K*K)
                A[J,J] += weight*(1-g)*np.array(
                    [[1,0,0,0],[0,a,-h,0],[0,h,a,0],[0,0,0,1]])
            for sign in (-1,1):
                dest = max(0, min(K, j+sign))
                row = np.zeros(n)
                row[J] = g/2 * np.array([1.,0,sign,0])
                ideal[4*dest:4*dest+2] += row
                event(dest,[1,1-nu,0,0],(1-b)*row)
                event(j,[1,0,0,sign],(1-b)*nu*(A[4*j]+sign*A[4*j+3])/2)
        ideal += A
        ideal[1::4] *= 1-nu; ideal[2::4] *= 1-nu
        event(0,[1,0,0,1],b*trace)
        direct = (1-b)*ideal + b*np.outer(prep[-1],trace)
        S, U = np.array(prep).T, np.array(rows)
        r = (1-b)*(1-nu)
        assert np.max(abs(direct-r*A-S@U)) < 2e-15
        Hs = np.linalg.solve(np.eye(n)-r*A,S)
        E = U@Hs
        assert E.min() > -1e-14 and np.max(abs(E.sum(axis=0)-1)) < 1e-13
        pi = stationary(E, np.ones(len(E)))
        assert pi.min() > -1e-13
        rho = Hs@pi; rho /= trace@rho
        errors.append(max(abs(rho-stationary(direct, trace))))
    assert max(errors) < 1e-12
    print('Event chain vs direct noisy channel:',len(errors),'cases. Max absolute error %.3g'%max(errors))


def window():
    # Enumerate all D=2,3 deterministic transition tables starting at 0.
    # For each t, k is uniform and we use the exact beta posterior moments.
    totals = count = 0
    T = 6
    for d in [2,3]:
        for table in product(range(d), repeat=2*d):
            mass = {(0,0):1}; risks = []
            for t in range(1,2*T):
                nxt = {}
                for (i,k), c in mass.items():
                    for x in [0,1]:
                        key = table[2*i+x], k+x
                        nxt[key] = nxt.get(key,0)+c
                mass = nxt
                if t<T: continue
                assert sum(mass.values()) == 2**t
                risk = 0
                for (i,k), c in mass.items():
                    v = F(i,d-1)
                    risk += F(c,(t+1)*comb(t,k))*(v*v-2*v*F(k+1,t+2)+F((k+1)*(k+2),(t+2)*(t+3)))
                assert risk >= F(1,6*(t+2))
                risks.append(risk)
            # Minimum over subsets of each size is the prefix of the sorted list.
            for k in range(1,T+1):
                mean = sum(sorted(risks)[:k])/k
                assert mean >= F(1,6*(2*T+1))
                assert mean >= F(k*k,54*7*(3*d+1)*T*T)  # 7 < e^2
                count += 1
            totals += 1
    print('Exact window checks:',totals,'transition tables,',count,'minimum subset means')


def promotion():
    checks = 0
    for n in [2,4,8,16,32,64]:
        u = F(1,4*n); v = (1-F(2,n))**2
        assert u*v/(1-(1-u)*v)<=F(1,8)
        for p,j in product([F(k,8) for k in range(9)],range(n+1)):
            x = F(j,n)
            up, down = p*(1-x), (1-p)*x
            assert (up-down)/n == (p-x)/n
            loss = (up*(x+F(1,n)-p)**2 + down*(x-F(1,n)-p)**2
                    + (1-up-down)*(F(2*j,2*n)-p)**2)
            assert loss <= (1-F(2,n))*(x-p)**2 + F(1,n*n)
            checks += 1
    print('Exact promotion and drift checks:', checks)


def visits():
    q = F(1,128)
    assert F(9,16)**12 + F(9**12,2**48) < q
    assert (1+q)/8+34*q < 1
    assert 4*exp(-2**23/(2*256**2))<2**-48
    assert sqrt(2)/256+1/512<1/128
    tol = F(1,128) + F(1,131072)
    assert F(5,4)/(16+F(9,4)**2)-tol>F(1,32)
    assert F(9,400)+tol<F(1,32)
    assert 1/(4*(625+F(9,4)**2))-F(1,131072)>F(1,2600)
    assert 2**-50+21*exp(-2*65536/2600)<2**-48
    # Verify geometric-probe identity and all admissible sign intervals
    # at sampled scales. No simulation of the astronomical stopping time.
    count = 0
    for l,nu,p,r in product(range(9),[0,.0001,.0625,.5],range(17),range(17)):
        w = 2.**-l; h=w
        while h*h<nu: h*=2
        g=h*h/(1+h*h)
        z=1-h*h/4+1j*h*(p-r)/32
        xi = g/(1-(1-g)*(1-nu)*z)
        target = 1/(1.25+nu*(h**-2-.25)-1j*(1-nu)*(p-r)/(32*h))
        assert abs(xi-target)<2e-11
        if w<=abs(p-r)/16<=50*h:
            assert abs(xi.imag) >= w/(2600*h)
        count += 1
    for j in range(-600,601):
        z = F(j,32)
        # On an advance the two extreme signs are known. For the largest
        # positive index a, a positive and a+1 negative must both be possible.
        for a in range(-10,10):
            if a-z<1 and z-(a+1)<1:
                assert abs(a+F(1,2)-z)<=F(3,2)
    print('Anytime constants, sign intervals and',count,'noisy probe identities passed')


def counting():
    count = 0
    for m in range(1,12):
        for a in range(2**m+1):
            g = 2*a-2**m-1
            assert g and (g>0)==(a>2**(m-1))
            assert max(F(2*2**k*abs(g),4**k+g*g) for k in range(m+2)) >= F(4,5)
            count += 1
    for seq in product(range(-3,4),repeat=5):
        S = sum(c * 16**(4-i) for i,c in enumerate(seq))
        first = next((x for x in seq if x),0)
        assert (S>0)-(S<0)==(first>0)-(first<0)
    print('Majority cases:',count,'ordered sign tests:',7**5)
    # Exact binomial tail of nearest-lattice decoding for small advice dice.
    count = 0
    for k,w in [(2,1),(2,2),(3,1)]:
        n = 16*k*k*4**w
        den = 2*k*2**w
        for j in range(2**w):
            a = 2*j+1
            tail = sum(comb(n,x)*a**x*(den-a)**(n-x)
                       for x in range(n+1) if abs(den*x-a*n)>=n)
            assert 16*tail<=den**n
            count += 1
    print('Exact advice roll tail checks:',count)


if __name__=='__main__':
    events(); window(); promotion(); visits(); counting()
