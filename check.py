import sympy as S
x,t=S.symbols('x t')
g=S.Poly(x**171-1,x,modulus=7)
for h,d in zip([(1+x**3)**57-1,(x-5)**171-1,(1-5*x)**171-1],[21,7,0]):
 g=S.gcd(g,S.Poly(h,x,modulus=7)); assert g.degree()==d; print('Fermat gcd',d,g.as_expr())
a=x; X=-(1+5*a+a*a)/12; Y=-(105+57*a+9*a*a)/64
assert S.rem(X**6-Y**2-1,a**3-17,a)==0
assert S.rem(Y+X**3-4*(X-1)-1,a**3-17,a)==0
F=2*t**7-27*t**6+78*t**5-179*t**4+240*t**3-192*t**2+72*t-12
assert -3*F.subs(t,4)==306**2
assert -3*F.subs(t,0)==36
res=[i for i in range(11) if any((j*j+3*F.subs(t,i))%11==0 for j in range(11))]
assert res==[0,4,6,8]; print('sign curve residues',res)
assert S.rem(-3*F,t*t+9*t+4,t,domain=S.GF(11))==0
print('quadratic factor values',[(i,(i*i+9*i+4)%11) for i in res])
# Norm obstruction for the exceptional x
print("norm x",S.resultant(a**3-17,X,a))
assert S.resultant(a**3-17,X,a)==-S.Rational(5,4)
assert S.resultant(a**3-17,Y,a)==-S.Rational(27,4)
print('exceptional point and norm checked')
