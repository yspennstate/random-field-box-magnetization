from math import *
from itertools import product
for d in (2,3):
    b=(4-d)/2;a=(2+b-hypot(2,b))/2
    assert abs(b*(1-a)/(2-a)-a)<1e-12 and b/(2-a)<1
    print(d,a)
# 2 sites with fixed ends, 32 angular states; twist is an exact permutation
def fw(t,J):
    Z=W=0
    for i,j in product(range(32),repeat=2):
        x=i*tau/32;y=j*tau/32
        b=exp(J*(cos(x)+cos(x-y)+cos(y))+.8*cos(x-t)+sin(y+t)+.4*(cos(x)+cos(y)))
        Z+=b;W+=b*.4*(cos(x)+cos(y))
    return log(Z),W/Z
for J in [0,1]:
    f,w=fw(0,J)
    for t in [tau/32,tau/16]:
        diff=f-(fw(t,J)[0]+fw(-t,J)[0])/2
        # Bond angle differences are t, 2t, t. The curvature cost is 3 J t².
        slack=3*J*t*t+w*(1-cos(t))-diff
        assert slack >= -1e-12, (J,t,slack)
        print('J',J,'angle',t,'twist slack',slack)
