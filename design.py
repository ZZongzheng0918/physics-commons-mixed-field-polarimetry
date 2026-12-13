"""Compute rational near-optimal nodes and certify their exact fixed-design error.

Example: python -I -B design.py 3 1/4 1/2 1e-9
Input A=a/R, B=b/R and eta=epsilon/(M*a**1.5) are exact rationals.
"""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import runpy
from mpmath import mp

certify = runpy.run_path(str(Path(__file__).with_name('exact_checks.py')))['certify']


def as_mp(x):
    return mp.mpf(x.numerator) / x.denominator


def place(m, A, B, eta, digits, corrected=True):
    if not __debug__:
        raise RuntimeError("Run without -O. Exact certificate assertions are required.")
    if not (m >= 2 and 0 < A < B < 1 and 0 < eta < 1 and digits >= 2):
        raise ValueError("Require m>=2, 0<A<B<1, 0<eta<1 and digits>=2.")
    with mp.workdps(digits+40):
        a = as_mp(A)
        D = 1-a*a
        h = mp.root(as_mp(eta),m)
        C = mp.power(2,mp.mpf(m-1)/m)
        grid = 10**digits
        q = []
        for i in range(m):
            s = C*(1-mp.cos(mp.pi*i/m))
            beta = -a*s*s - 3*D*s*(s-C)/(2*m*a) if corrected else 0
            x = a + D*h*(s+h*beta)
            if x < a:
                raise ValueError("Noise too large for the asymptotic rule.")
            q.append(Q(int(mp.nint(mp.sqrt(x/a)*grid)),grid))
    X = [A*z*z for z in q]
    delta = [eta/z**3 for z in q]
    if X != sorted(set(X)) or X[0] != A or X[-1] > B:
        raise ValueError("Rounded points collide or violate the interval. Check noise and digits.")
    try:
        radius, alpha = certify(X,delta)
    except AssertionError as err:
        raise ValueError("Pick certificate failed. Do not use this design at the supplied noise.") from err
    return X,radius,alpha


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("m",type=int)
    for name in ("A","B","eta"):
        p.add_argument(name,type=Q)
    p.add_argument("--digits",type=int,default=16,help="decimal places for sqrt(x/A)")
    p.add_argument("--leading",action="store_true",help="omit the second-order node correction")
    p.add_argument("--exact",action="store_true",help="print rational values")
    p.add_argument("--readings",nargs="+",type=Q,help="measured f values in increasing node order")
    args = p.parse_args()
    if args.readings and len(args.readings) != args.m:
        p.error("provide one reading per distinct bias")
    try:
        X,r,alpha = place(args.m,args.A,args.B,args.eta,args.digits,not args.leading)
    except ValueError as err:
        p.error(str(err))
    def fmt(x):
        if args.exact:
            return str(x)
        with mp.workdps(args.digits+20):
            return mp.nstr(as_mp(x),args.digits+2)
    print("Exact fixed-design Pick test PASS")
    print("x = u/R                         alpha")
    for x,c in zip(X,alpha):
        print("%-32s%s" % (fmt(x),fmt(c)))
    print("normalized radius 12 E(X)/M =",fmt(r))
    print("d_p estimate = sum(alpha[i]*y[i])/12")
    if args.readings:
        print("d_p estimate =",fmt(sum(c*y for c,y in zip(alpha,args.readings))/12))
    if not args.exact:
        print("Display rounded. Use --exact for the certified rational values.")


if __name__ == "__main__":
    main()
