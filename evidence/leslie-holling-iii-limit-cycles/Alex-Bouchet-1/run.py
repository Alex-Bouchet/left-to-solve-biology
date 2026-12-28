"""Closed transverse sections for a box about the example of 0thomas (#403).

The nominal data come from #403. See also #404 and #1256 for earlier boxes.
The proof here evolves signed flux, with no phase variable to enclose.
"""
import json
from fractions import Fraction as Q
from math import ceil, lcm

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

A, B, s = map(Q, (".483192065", "1.049153416", ".99022810793"))
K = 100
a = K / (A * B)
b = -Q(".99") - 1/A - 1/B
m = Q(".99") * (1+a+b)
c = A * B / 100
centres = tuple(map(Q, (
    ".974789403621158396888915995855683977",
    "1.076496284961313116445011757381503822",
    "1.077077961869790708446586438509994114",
    "1.079431118863530537435330127112723208",
    "1.087493478854498701959209815868094566",
)))
rho = Q("3e-15")
assert 0 < rho < Q("1e-5") and min(s, a, m) > 0
assert b*b*(1+rho)**2 < 4*a*(1-rho)
p, j, k, l, n, u, v, w = coeff = (
    c, c*(b-Q(1,K)), c*(a-b/K-m), -c*a/K,
    c*m, c*s, c*s*b, c*s*a)
for root in A, 1, B:
    assert p+root*(j+root*(k+l*root)) == 0

D = lcm(*(x.denominator for x in coeff))
C = [int(x*D) for x in coeff]
S = 10**48
degree = 20


def dot(x, y, i):
    return sum(x[r]*y[i-r] for r in range(max(0, i-len(y)+1), min(len(x), i+1)))


def series(X, Z, scale=Q(1), build=False):
    """Build nominal coefficients, or check a supplied polynomial on [0,1].

    X,Z have denominator S, Y has S^2, U,V,trace have D*S^3.
    Field has D*S^4. Include every residual coefficient up to degree 4d.
    """
    P,J,H,L,N,U0,V0,W = C
    Y, U, V = [], [], []
    T = 0
    E = [0, 0]
    for i in range(degree if build else 4*degree+1):
        if i <= 2*degree:
            Y.append(dot(X,X,i))
        if i <= 3*degree:
            x = X[i]*S*S if i <= degree else 0
            y = Y[i]*S if i <= 2*degree else 0
            z = Z[i]*S*S if i <= degree else 0
            r = dot(X,Y,i)
            mz = N*dot(Y,Z,i)
            wz = U0*z+V0*S*dot(X,Z,i)+W*dot(Y,Z,i)
            U.append((P*S**3 if i == 0 else 0)+J*x+H*y+L*r+mz)
            V.append(U[-1]-wz)
            if not build:
                tr = ((J-V0)*x+(2*H+N-W)*y+3*L*r+mz+2*wz
                      -(U0*S**3 if i == 0 else 0))
                T += Q(tr,i+1)
        f = dot(X,U,i)
        g = (S*V[i] if i < len(V) else 0)-dot(Z,V,i)
        den = D*S**3*(i+1)
        if build:
            X.append(f//den)
            Z.append(g//den)
        else:
            for t, (ar, val) in enumerate(((X,f),(Z,g))):
                der = ar[i+1]*den if i < degree else 0
                E[t] += abs(val*scale.numerator-der*scale.denominator)
    if not build:
        d = D*S**4*scale.denominator
        return Q(E[0],d), Q(E[1],d), scale*T/(D*S**3)


def cut(X, Z, start):
    """Close the final arc exactly. Quality of root guess only affects defect."""
    lo, hi = 0, S
    while hi-lo > 1:
        t = (lo+hi)//2
        value = 0
        for z in reversed(Z):
            value = z + value*t//S
        if value > 0:
            lo = t
        else:
            hi = t
    scale = Q(hi,S)
    for poly, goal in ((X,start),(Z,0)):
        for i in range(1,len(poly)):
            poly[i] = (poly[i]*hi**i)//S**i
        poly[1] += goal-sum(poly)
    return scale


def path(mid):
    start = int(mid*S)
    x, z = start, 0
    assert Q(start,S) == mid
    for i in range(5000):
        X, Z = [x], [z]
        series(X,Z,build=True)
        last = z > 0 and sum(Z) <= 0
        scale = cut(X,Z,start) if last else Q(1)
        yield X,Z,scale,last
        x,z = sum(X),sum(Z)
        if last:
            assert x == start and z == 0
            return
    raise AssertionError("no return")


class I:
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, y):
        if isinstance(y,I):
            return I(self.lo+y.lo,self.hi+y.hi)
        return I(self.lo+y,self.hi+y)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,y):
        return self + (-y)

    def __rsub__(self,y):
        return -self + y

    def __mul__(self,y):
        if isinstance(y,I):
            vals = (self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        else:
            vals = (self.lo*y,self.hi*y)
        return I(min(vals),max(vals))

    __rmul__ = __mul__

    def __abs__(self):
        return max(-self.lo,self.hi)

    def __repr__(self):
        return str((self.lo,self.hi))


def hull(t,u):
    return I(min(t,u),max(t,u))


def spread(r):
    return I(-r,r)


def cover(X):
    return I(Q(X[0]+sum(min(t,0) for t in X[1:]),S),
             Q(X[0]+sum(max(t,0) for t in X[1:]),S))


def up(x):
    return Q(ceil(x*S),S)


def normal(x,z):
    M = n*x*x
    W = u+x*(v+w*x)
    U = p+x*(j+x*(k+l*x))+M*z
    f,g = x*U,(1-z)*(U-W*z)
    norm = max(abs(g),abs(f)/50)
    return up(-g/norm),up(f/(2500*norm))


# P/c = (1-x/K)r D - m H x^2. Bound the changes by monomial.
# No monomial has more than three factors, counting 1/K.
eps = rho*(1+rho)**3/(1-rho)**2
dp = c*eps
dj = 2*c*eps*(abs(b)+Q(1,K))
dk = c*eps*(2*a+3*abs(b)/K+2*m)
dl = 3*eps*abs(l)
dn,du,dv,dw = 2*n*eps,2*u*eps,2*abs(v)*eps,2*w*eps


def exp_upper(t):
    # Constant term and linear term, with the whole tail bounded absolutely.
    assert abs(t) < 1
    return up(1+t+t*t/(2-abs(t)))


def bound(mid, rad, orientation):
    # V(0) = integral of -G(x,0) from mid to mid +/- rad.
    section = mid+spread(rad)
    sg = -l*(section-A)*(section-1)*(section-B)
    diff = dp+abs(section)*(dj+abs(section)*(dk+abs(section)*dl))
    initial = sg+spread(diff)
    assert initial.lo > 0
    size, source = up(rad*initial.hi), Q(0)
    moments = [I(0,0)]*8
    ref = uncertainty = Q(0)
    qx,qz = Q(1),Q(0)
    signs = []
    for i, (X,Z,h,last) in enumerate(path(mid)):
        rx,rz,T = series(X,Z,h)
        x,z = cover(X),cover(Z)
        bx,bz = (Q(1),Q(0)) if last else normal(Q(sum(X),S),Q(sum(Z),S))
        r,t = hull(qx,bx),hull(qz,bz)
        turn = abs(bx*qz-bz*qx)
        qx,qz = bx,bz

        P = l*(x-A)*(x-1)*(x-B)
        M = n*x*x
        W = u+x*(v+w*x)
        R = -u+x*(-v+(n-w)*x)
        U = P+M*z
        f,g = x*U,(1-z)*(P+R*z)
        d0 = (f*t-g*r).lo
        assert d0 > 0, (i,x,z,r,t,f,g)
        # Parameter variation evaluated on the reference arc.
        Xmax = abs(x)
        deltaU = dp+Xmax*(dj+Xmax*(dk+Xmax*dl))+dn*Xmax**2*abs(z)
        deltaW = du+Xmax*(dv+dw*Xmax)
        deltaF = Xmax*deltaU
        deltaG = abs(1-z)*(deltaU+abs(z)*deltaW)
        forcing = up(h*abs(x*(1-z)*z)*(abs(W)*deltaU+abs(U)*deltaW)
                     +rx*(abs(g)+deltaG)+rz*(abs(f)+deltaF))

        # A trial tube. All subsequent estimates are conditional on inclusion
        # and a strict first-exit test closes the argument on this step.
        width = up(Q(6,5)*(size+forcing)/d0)
        xx,zz = x+spread(width*abs(r)),z+spread(width*abs(t))
        assert xx.lo > 0 and zz.hi < 1
        H = xx.hi
        pp = l*(xx-A)*(xx-1)*(xx-B)
        px = l*((xx-A)*(xx-1)+(xx-1)*(xx-B)+(xx-B)*(xx-A))
        mm = n*xx*xx
        rr = -u+xx*(-v+(n-w)*xx)
        # Spatial derivatives of F,G at nominal parameters.
        fx = pp+xx*px+3*mm*zz
        fz = xx*mm
        gx = (1-zz)*(px+(-v+2*(n-w)*xx)*zz)
        gz = rr*(1-2*zz)-pp
        # Transverse change of det(field,q), including parameter variation.
        dU = dp+H*(dj+H*(dk+H*dl))+dn*H**2*abs(zz)
        dW = du+H*(dv+dw*H)
        df = H*dU
        dg = abs(1-zz)*(dU+abs(zz)*dW)
        gap = up(width*abs((fx-gz)*r*t+fz*t*t-gx*r*r)
                 +df*abs(t)+dg*abs(r))
        lower = d0-gap
        assert lower > 0, i
        jacerr = up((rx*abs(t)+rz*abs(r)+width*turn+h*gap)/lower)
        assert jacerr < h
        # Trace = xP' + R + (M+2W)z
        az = mm+2*(u+xx*(v+w*xx))
        ax = px+xx*(2*k+6*l*xx)-v+2*(n-w)*xx+(2*(n+2*w)*xx+2*v)*zz
        tr = xx*px+rr+az*zz
        dtr = H*(dj+H*(2*dk+3*H*dl))+dn*H**2+dW+(dn*H**2+2*dW)*abs(zz)
        err = up(h*(width*abs(ax*r+az*t)+dtr)+jacerr*(abs(tr)+dtr))
        growth = exp_upper((h+jacerr)*max(0,tr.hi+dtr))
        assert (size+forcing)*growth < width*lower, i
        if zz.lo <= 0 <= zz.hi:
            test = (1-zz)*(pp+rr*zz)+spread(dg)
            assert test.lo > 0 or test.hi < 0, (i,xx,zz,test)
            sign = 1 if test.lo > 0 else -1
            if not signs or sign != signs[-1]:
                signs.append(sign)

        prop = exp_upper(T+err)
        # The same parameter changes multiply their signed kernels all
        # around the orbit. Keep each integral separate until the return.
        factor = I(1/exp_upper(-T+err),prop)
        part = I(1+(h+jacerr)*min(0,tr.lo-dtr),growth)
        base = h*x*(1-z)*z*part
        kernels = (W,W*x,W*x*x,W*x*x*x,W*x*x*z,-U,-U*x,-U*x*x)
        for ii,(moment,kernel,radius) in enumerate(zip(
                moments,kernels,(dp,dj,dk,dl,dn,du,dv,dw),strict=True)):
            val = moment*factor+base*kernel*radius
            moments[ii] = I(-up(-val.lo),up(val.hi))
        defect = rx*(abs(g)+deltaG)+rz*(abs(f)+deltaF)
        source = up(source*prop+defect*growth)
        size = up(size*prop+forcing*growth)
        ref += T
        uncertainty += err
    assert signs == [-1,1,-1], signs
    source += sum(map(abs,moments))
    margin = abs(ref)-uncertainty
    needed = rad*initial.lo*margin/(1+margin)
    assert orientation*ref > uncertainty
    assert margin > 0 and source < needed
    span = (-ceil(-(ref-uncertainty)*10**9),ceil((ref+uncertainty)*10**9))
    print("steps",i+1,"log multiplier x 10^9",span,
          "forced error x 10^18 <=",ceil(source*10**18),
          "homogeneous gap x 10^18 >=", int(needed*10**18),flush=True)


def main():
    radii = map(Q,("1e-6","2e-6","1.2e-6","2e-6","5e-6"))
    previous = Q(0)
    count = stable = 0
    for mid, rad, sign in zip(centres,radii,(1,1,-1,1,-1),strict=True):
        assert rad > 0 and previous < mid-rad
        previous = mid+rad
        bound(mid,rad,sign)
        count += 1
        stable += int(sign < 0)
    assert count == 5 and stable == 2
    print("Certified",count,"of which",stable,"attract")
    print(json.dumps({"interval":[str(count),str(count)]}))


if __name__ == "__main__":
    main()
