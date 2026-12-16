"""Numerical quadrature of the forced body tangent; compare unequal ray radii."""
import mpmath as m
assert __debug__
m.mp.dps=80
I=m.eye(2)
X=m.matrix([[0,1],[1,0]])
Y=m.matrix([[0,-1j],[1j,0]])
Z=m.matrix([[1,0],[0,-1]])
nodes,weights=m.gauss_quadrature(8,"legendre")

def ray(f,az,g):
    E=m.cos(az)*X+m.sin(az)*Y
    result=m.zeros(2)
    for x,w in zip(nodes,weights):
        l=f*(x+1)/2
        Q=m.cos(g)*I-1j*m.sin(g)*(m.cos(l)*Z+m.sin(l)*E)
        dQ=-1j*m.sin(g)*(-m.sin(l)*Z+m.cos(l)*E)
        result+=1j*Q.H*dQ*f*w/(2*m.sin(g))
    return result

def exc(t,a,g,r):
    f=r*t
    W=ray(f,0,g)-ray(r,a,g)
    gap=m.norm(W)**2/2-(f*f+r*r-2*f*r*m.cos(a))
    return gap*12/(m.cos(g)*r*f)**2

g=m.atan(m.mpf(7)/3)
for deg in ['.0001','1','25','59.99','60','90','119.99','120']:
    a=m.mpf(deg)*m.pi/180
    u=2+2*m.sin(a/2) if m.mpf(deg)<60 else (m.mpf('3.8') if deg=='120' else 4)
    t=(u+m.sqrt(u*u-4))/2
    r=m.mpf('1e-10')
    val=exc(t,a,g,r)
    rev=exc(1/t,a,g,r*t)
    limit=4*m.tan(g)*m.sqrt(u*u-4)*m.sin(a)-(u*u+4-4*u*m.cos(a))
    assert abs(val-limit)<m.mpf("1e-15")
    assert val>0>rev and exc(1,a,g,r)<0
    print("degrees",deg,"scaled excess",m.nstr(val,9),"reversed",m.nstr(rev,9))
assert exc(2+m.sqrt(3),m.pi*2/3,m.pi/4,r)<0
print("PASS")
