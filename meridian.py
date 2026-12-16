"""High-precision Pauli matrix test of (4)–(6), independent of quaternion formulas."""
import mpmath as m

m.mp.dps=65
I=m.eye(2)
X=m.matrix([[0,1],[1,0]])
Y=m.matrix([[0,-1j],[1j,0]])
Z=m.matrix([[1,0],[0,-1]])
basis=(X,Y,Z)

def SU(angle,A):
    return I*m.cos(angle)-1j*A*m.sin(angle)

def lift(g,s,t,f,p):
    J=(Y*m.cos(p)-X*m.sin(p))*(s*m.mpf('.5'))
    q=SU(s*g,Z)
    M=(1-t)*J+t*q.H*J*q
    length=m.sqrt(m.re((M*M)[0,0]))
    return SU(s*t*g,Z)*SU(f*length,M/length)*SU(-f/2,J*2)

def spin(H):
    return m.matrix([m.re((H*A)[0,0]+(H*A)[1,1])/2 for A in basis])

dt=m.mpf('1e-27')
df=m.mpf('1e-17')
def field(g,s,t,f,p):
    a=lift(g,s,t,f,p)
    at=(lift(g,s,t+dt,f,p)-lift(g,s,t-dt,f,p))/(2*dt)
    return spin(1j*at*a.H)

def dot(x,y):
    return sum(u*v for u,v in zip(x,y))

cases=0
worst=0
ratios=[]
for g in map(m.mpf,['.15','.72','1.23','1.55']):
    S=m.sin(g)
    for s in [-1,1]:
        for t in map(m.mpf,['0','.2','.5','.8','1']):
            p=m.mpf('.73')
            for k in [3,5,7]:
                f=m.mpf(2)**(-k)
                n=s*m.cos(f)*Z+m.sin(f)*(m.cos(p)*X+m.sin(p)*Y)
                assert m.norm(lift(g,s,0,f,p)-I)<1e-60
                assert m.norm(lift(g,s,1,f,p)-SU(g,n))<1e-60
                a=(field(g,s,t,f+df,p)-field(g,s,t,f-df,p))/(2*df)
                b=(field(g,s,t,f,p+df)-field(g,s,t,f,p-df))/(2*df)
                speed=m.norm(a)
                worst=max(worst,abs(speed-S))
                assert m.norm(b)<=S*f
                assert abs(dot(a,b))<=f**3
                cases+=1
                # Set normal speed factor 1 and tangential phase slope f.
                # Without the slack a nonzero cross term overshoots S^2.
                if g==m.mpf('1.23') and t==m.mpf('.2') and s==1:
                    A,B,C=dot(a,a),f*dot(a,b),f**2*dot(b,b)
                    excess=(A+C+m.sqrt((A-C)**2+4*B**2))/2-S*S
                    assert excess>0
                    ratios.append(excess/f**8)
                    scale=1-f**8
                    assert (S*S-A*scale**2)*(S*S-C)>(scale*B)**2
assert worst<1e-19
assert max(ratios)<1.05*min(ratios)
print("samples",cases,"max speed error",m.nstr(worst,6))
print("no slack, Gram overshoot/f^8:",[m.nstr(x,8) for x in ratios])
print("PASS")
