"""Pauli matrices, finite differences on (6)-(9), direct generator quadratures."""
import mpmath as m
m.mp.dps=65
assert __debug__
I=m.eye(2)
X=m.matrix([[0,1],[1,0]])
Y=m.matrix([[0,-1j],[1j,0]])
Z=m.matrix([[1,0],[0,-1]])
def su(t,H):
    return I*m.cos(t)-1j*H*m.sin(t)
def tr(A):
    return A[0,0]+A[1,1]
def power(U,t):
    c=m.re(tr(U))/2
    if abs(c-1)<m.mpf("1e-55"):
        return I
    a=m.acos(c)
    return m.cos(a*t)*I+(m.sin(a*t)/m.sin(a))*(U-c*I)

def path(g,s,t,y,x,D):
    p=x/2
    q=y*(1-D*p*p)
    Q0=su(s*g,Z)
    J=s*Y/2
    M=(1-t)*J+t*Q0.H*J*Q0
    r=m.norm(M)/m.sqrt(2)
    mer=su(s*t*g,Z)*su(q*r,M/r)*su(-s*q/2,Y)
    b=s*m.cos(q)*Z+m.sin(q)*X
    n=m.cos(p)*b+m.sin(p)*Y
    end=su(g,n)
    return mer*power(su(g,b).H*end,t),end
dt=m.mpf('1e-25')
dx=m.mpf('1e-15')
def generator(g,s,t,y,x,D):
    def U(v):
        return path(g,s,v,y,x,D)[0]
    return (1j/(2*dt))*(U(t+dt)-U(t-dt))*U(t).H


def norm2(H):
    return m.re(tr(H.H*H))/2
def ratio(g,s,t,y,x,D):
    def F(a,b):
        return generator(g,s,t,a,b,D)/(2*dx*m.sin(g))
    a=F(y+dx,x)-F(y-dx,x)
    b=F(y,x+dx)-F(y,x-dx)
    u,v,w=norm2(a),norm2(b),m.re(tr(a.H*b))/2
    return (u+v+m.sqrt((u-v)**2+4*w*w))/2
D=8
cases=bad=0
worst=0
minslack=1000
for g in [m.mpf(".05"),m.mpf(".82"),m.atan(m.mpf(7)/3),m.mpf("1.56")]:
    for s in [-1,1]:
        for t in map(m.mpf,['0','.31','.5','1']):
            for y,x in [(".002","0"),("0",".001"),("-.002","-1e-6"),(".001",".002")]:
                y,x=m.mpf(y),m.mpf(x)
                cases+=1
                a,b=path(g,s,1,y,x,D)
                assert m.norm(a-b)<1e-55
                assert m.cos(x/2)*m.cos(y*(1-D*x*x/4))<=m.cos(y)
                z=ratio(g,s,t,y,x,D)
                if not x:
                    worst=max(worst,abs(z-1))
                else:
                    minslack=min(minslack,(1-z)/(x*x))
                    if ratio(g,s,t,y,x,0)>1+x*x/1000:
                        bad+=1
print("Gram checks",cases,"max axial error",m.nstr(worst,6),
      "min normalized slack",m.nstr(minslack,7),"D=0 violations",bad)
assert worst<1e-17 and minslack>0 and bad>0
print("PASS")
