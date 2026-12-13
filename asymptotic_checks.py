"""Numerical cross-checks of the symbolic proof. Requires mpmath."""
from mpmath import mp

mp.dps = 120


def design(m):
    C = mp.power(2, mp.mpf(m-1)/m)
    return C, [C*(1-mp.cos(mp.pi*i/m)) for i in range(m)]


def lift(A, h, s):
    """Unscaled interpolation, kept independent of the expansion."""
    m = len(s)
    x = [A + (1-A**2)*h*z for z in s]
    row = [(-1)**i * h**m * (A/u)**mp.mpf("1.5") for i,u in enumerate(x)]
    pars = []
    for i, u in enumerate(x):
        a = row[0]
        assert abs(a) < 1
        pars.append(a)
        row = [(v-a)/(1-a*v)/((u-z)/(1-u*z)) for z,v in zip(x[i+1:],row[1:])]
    r = mp.mpf(1)
    for u,a in reversed(list(zip(x,pars))):
        r = (a+u*r)/(1+a*u*r)
    return r


def FG(A,s):
    D = 1-A**2
    m = len(s)
    w = [1/mp.fprod(abs(x-y) for j,y in enumerate(s) if i != j)
         for i,x in enumerate(s)]
    S = sum(w)
    L = sum(s)
    W = sum(v*x for v,x in zip(w,s))
    e2 = (L**2 - sum(x**2 for x in s))/2
    G = D/A*e2 + (D/A-A)*L*S - (m*A+5*D/(2*A))*W - A*S**2
    return L+S, G


def J(A,h,s):
    return (lift(A,h,s)-A**len(s))/(h*A**(len(s)-1)*(1-A**2))



def check_beta():
    # Second-order design must cancel the O(h) part of every free derivative.
    # Use centered differences of the original lift, without F or G.
    step, t = mp.mpf('1e-24'), mp.mpf('1e-14')
    worst = mp.mpf(0)
    for m in range(2,13):
        C,s = design(m)
        for A in map(mp.mpf, ('0.07','0.25','0.6','0.95')):
            beta = [-A*x*x - 3*(1-A**2)*x*(x-C)/(2*m*A) for x in s]
            for j in range(1,m):
                def gradient(h):
                    z = [x + h*b for x,b in zip(s,beta)]
                    z[j] += step
                    plus = J(A,h,z)
                    z[j] -= 2*step
                    minus = J(A,h,z)
                    return (plus-minus)/(2*step*h)
                err = abs(2*gradient(t/2)-gradient(t))
                worst = max(worst,err)
                assert err < mp.mpf('1e-19'), (m,A,j,err)
    print("corrected free-node gradients PASS, max extrapolated residual",mp.nstr(worst,5))

def main():
    assert __debug__, "run without -O"
    check_beta()
    h = mp.mpf('1e-20')
    for m in range(2,13):
        C,s = design(m)
        largest = 0
        for A in map(mp.mpf, ('0.07','0.25','0.6','0.95')):
            D = 1-A**2
            F,G = FG(A,s)
            expected = C**2*((2*m**2-3*m-3)*D/(4*A)-3*m*A/2)
            assert abs(F-m*C) < mp.mpf('1e-100')
            assert abs(G-expected) < mp.mpf('1e-100')
            if m == 2:
                assert abs(A*D*G + D*(1+11*A**2)/2) < mp.mpf('1e-100')
            for points in (s, [mp.mpf('0.3')+i+i*i/mp.mpf(10) for i in range(m)]):
                f,g = FG(A,points)
                def coefficient(step):
                    return (J(A,step,points)-f)/step
                # Cancel the first error term by extrapolation.
                err = abs(2*coefficient(h/2)-coefficient(h)-g)/(1+abs(g))
                largest = max(err,largest)
                assert err < mp.mpf('1e-30'), (m, A, err)
        print("m=%2d  scaled second-coefficient residual %s" % (m,mp.nstr(largest,4)))
    # Independent stationary-point search in the full two-node objective.
    for A in map(mp.mpf, ('0.07','0.25','0.6','0.95')):
        def slope(step):
            def derivative(x):
                return mp.diff(lambda z: lift(A,step,[0,z]), x)
            gap = mp.findroot(derivative, mp.sqrt(2))
            return (gap-mp.sqrt(2))/step
        t = mp.mpf('1e-12')
        assert abs(2*slope(t/2)-slope(t)+2*A) < mp.mpf('1e-19')
    print("two-bias shift -2A PASS")
    A = mp.mpf('0.25')
    print("m=3, A=1/4, leading design, radius and error after two terms")
    C,s = design(3)
    F,G = FG(A,s)
    for power in (2,3,4,5,6):
        step = mp.mpf(10)**(-power)
        r = lift(A,step,s)
        approx = A**3+A**2*(1-A**2)*step*(F+step*G)
        print("h=1e-%d  r=%s  residual=%s" % (power,mp.nstr(r,18),mp.nstr(r-approx,6)))


if __name__ == "__main__":
    main()
