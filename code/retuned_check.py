import sympy as sp
x,nu,K,h=sp.symbols('x nu K h',positive=True)
g=h**2/(1+h**2); a=1-h**2/4; c=h/4
zb=(1-nu)*(a+sp.I*c/K*x)
for pref,name in [((1-nu),'every-tick, no flag'),(1,'flagged (fresh qubit undephased)')]:
    S=pref*g/(1-(1-g)*zb)
    mu=sp.simplify(sp.im(sp.expand_complex(S)))
    num,den=sp.fraction(sp.together(mu)); P=sp.Poly(sp.expand(den),x); L=P.LC()
    A=sp.factor(sp.simplify(sp.expand(num)/x/L)); B=sp.factor(sp.simplify(P.as_expr().coeff(x,0)/L))
    print(name,'A=',A,' B=',B)
s=sp.symbols('s',positive=True)
print('paper (Proposition 2, no flag): A=4s; with a flag A=4s/(1-nu); in both cases B=s^2((5+(4/h^2-1)nu)/(1-nu))^2 with s=Kh')
