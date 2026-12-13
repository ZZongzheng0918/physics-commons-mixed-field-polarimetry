"""Exact independent Pick support certificates. Only the Python standard library."""
from fractions import Fraction as Q
from itertools import product
from math import cos, pi, sqrt


def schur(x, y):
    """Upper endpoint for exact real data with strict Schur parameters."""
    coefficients = []
    row = list(y)
    for j, point in enumerate(x):
        c = row[0]
        assert abs(c) < 1
        coefficients.append(c)
        row = [((v - c) * (1 - point * z)) / ((1 - c * v) * (point - z))
               for z, v in zip(x[j + 1:], row[1:])]
    r = 1
    for z, c in reversed(list(zip(x, coefficients))):
        r = (c + z * r) / (1 + c * z * r)
    return r


def solve_pd(K, b):
    """Positive pivots certify positive definiteness for this symmetric K."""
    n = len(b)
    rows = [list(row) + [v] for row, v in zip(K, b)]
    for j in range(n):
        p = rows[j][j]
        assert p > 0
        for i in range(j + 1, n):
            t = rows[i][j] / p
            for k in range(j, n + 1):
                rows[i][k] -= t * rows[j][k]
    sol = [Q(0)] * n
    for j in reversed(range(n)):
        sol[j] = (rows[j][n] - sum(rows[j][i] * sol[i] for i in range(j+1, n))) / rows[j][j]
    return sol


def matvec(K, v):
    return [sum(a*b for a, b in zip(row, v)) for row in K]


def certify(x, delta):
    """Certify the whole zero-data box, including all interior values, by a Pick tangent."""
    y = [d * (-1)**i for i, d in enumerate(delta)]
    assert all(isinstance(v, Q) for v in x + delta)
    assert all(0 < v < 1 for v in x) and x == sorted(set(x))
    r = schur(x, y)
    z, w = [Q(0)] + x, [r] + y
    G = [[1 / (1 - a*b) for b in z] for a in z]
    K = [[g * (1 - a*b) for g, b in zip(row, w)] for row, a in zip(G, w)]
    t = [Q(1)] + solve_pd([row[1:] for row in K[1:]], [-a for a in K[0][1:]])
    # K >= 0 with one zero eigenvalue by its vanishing Schur complement.
    assert matvec(K, t) == [0] * len(t)
    d = [a*b for a, b in zip(t, matvec(G, [v*u for v, u in zip(t, w)]))]
    assert d[0] > 0
    weights = [-v / d[0] for v in d[1:]]
    assert all(c*v >= 0 for c, v in zip(weights, y))
    intercept = r - sum(c*v for c, v in zip(weights, y))
    assert intercept >= 0
    assert intercept + sum(abs(c)*e for c, e in zip(weights, delta)) == r
    return r, weights


def gap_witness(x, delta, i):
    p = Q(1)
    vals = []
    for j, z in enumerate(x):
        if i != j:
            p *= z
            vals.append(abs((z-x[i])/(1-z*x[i])))
    prod = Q(1)
    for v in vals:
        prod *= v
    eta = min(Q(1), delta[i]/prod)
    assert eta*prod <= delta[i]
    return p * (x[i]+eta)/(1+x[i]*eta)


def main():
    assert __debug__, "run without -O"
    half = Q(1, 2)
    A = half**2
    assert certify([half], [A])[0] == Q(2, 3)
    assert certify([A, half], [Q(0), Q(0)])[0] == Q(1, 8)
    print("baseline exact radii 2/3 and 1/8 PASS")
    h = Q(1, 1000)
    for m in range(2, 11):
        # Floats merely select rational test inputs. All tests below are exact.
        C = 2**(1 - 1/m)
        roots = [Q(round(10**10 * sqrt(float(A + (1-A*A)*h*C*(1-cos(pi*i/m))))), 10**10)
                 for i in range(m)]
        x = [v**2 for v in roots]
        delta = [h**m * (half/v)**3 for v in roots]
        assert x[0] == A and x[-1] < half
        r, weights = certify(x, delta)
        assert max(gap_witness(x, delta, i) for i in range(m)) <= r
        if m <= 5:
            for signs in product([-1, 1], repeat=m):
                assert schur(x, [v*d for v,d in zip(signs, delta)]) <= r
        print("m=%d  r=%.14g  exact primal and dual PASS" % (m, float(r)))
    # A pair with a gap much smaller than h^m makes eta equal to one.
    x = [A, A+h**8, A+h]
    assert gap_witness(x, [h**3, h**3/2, h**3/2], 0) == x[1]*x[2]
    print("near-collision saturation PASS")


if __name__ == "__main__":
    main()
