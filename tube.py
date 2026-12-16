"""Check both orientations on boundaries assembled from independent offsets."""
import cmath
from math import pi,atan2

assert __debug__
def turns(vals):
    return sum(cmath.phase(y/x) for x,y in zip(vals,vals[1:]+vals[:1]))/(2*pi)

def boundary(n):
    # h=1. Horizontal length l=20n, n+1 runs.
    l=20*n
    total=(n+2)*l
    sides=[]
    for side in [-1,1]:
        path=[]
        def add(z,s):
            path.append((z,s/total if side==-1 else 0))
        s=0
        for j in range(n+1):
            d=(-1)**j
            x=0 if j==0 else (2*l if d<0 else l)
            start=x+20j*j
            length=2*l if j==0 else l
            for r in range(4*length):
                add(start+d*(r/4+1j*side),s+r/4)
            s+=length
            end=start+d*length
            if j<n:
                for r in range(200):
                    t=pi*r/200
                    add(end+10j-1j*(10-d*side)*cmath.exp(1j*d*t),s)
        add(end+1j*d*side,s)
        sides.append(path)
    cap=[(end-1j*d*cmath.exp(1j*pi*r/40),0) for r in range(1,40)]
    base=[(1j*cmath.exp(1j*pi*r/40),0) for r in range(1,40)]
    return sides[0]+cap+sides[1][::-1]+base

for n in [1,2,5,10,17]:
    row=boundary(n)
    z=[p for p,_ in row]
    assert max(abs(a-b) for a,b in zip(z,z[1:]+z[:1]))<.26
    assert min(map(abs,z))>.999
    assert abs(turns(z)-1)<1e-10
    for sign in [1,-1]:
        az=[cmath.exp(sign*2j*pi*s) for _,s in row]
        ref=[(p/abs(p))**sign for p in z]
        assert abs(turns(az)-sign)<1e-10
        assert abs(turns([a/b for a,b in zip(az,ref)]))<1e-10
        assert abs(turns([a*b for a,b in zip(az,ref)])-2*sign)<1e-10
    print("turns",n,"boundary samples",len(row),"relative degrees 0,0; wrong orientation 2,-2")
print("PASS")
