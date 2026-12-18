"""Two numerical routes and an integer check for maxima on a finite vertex set.

This module does not import the package under review or the previous calculations.
Coordinates are integers in units of one decimal half-step. Ratios cancel
the shared mass and length factors.
"""
from itertools import product, combinations
from fractions import Fraction as F
import mpmath as mp

DPS = 70
ROOT_SCALE = 10**38
ERR_SCALE = 10**62
ERR_RADIUS = 10**14  # absolute half-width 10**-48
AX = range(3)


def number(x):
    return mp.nstr(x, 54)


def eigen(w, rows):
    """Pairwise central moments, then a high-precision symmetric eigensolver."""
    J = mp.zeros(3, 3)
    for i, k in combinations(range(len(w)), 2):
        z = mp.matrix([mp.mpf(str(a)) - mp.mpf(str(b)) for a, b in zip(rows[i], rows[k])])
        J += w[i] * w[k] * ((z.T * z)[0] * mp.eye(3) - z * z.T)
    return tuple(mp.eigsy(J, eigvals_only=True))


def scatter_matrices(w, y, pairwise):
    """Yield each integer central scatter and a triple of coordinate sign masks."""
    n = len(w)
    masks = range(1 << n)
    edges = list(combinations(range(n), 2))
    weights = [w[i] * w[k] for i, k in edges]
    W = sum(w)

    def vector(col, code):
        z = [v + (1 if (code >> i) & 1 else -1) for i, v in enumerate(col)]
        if pairwise:
            return [z[i] - z[k] for i, k in edges]
        return z

    def bilinear(a, b):
        if pairwise:
            return sum(m * u * v for m, u, v in zip(weights, a, b))
        return W * sum(m * u * v for m, u, v in zip(w, a, b)) - (
            sum(m * u for m, u in zip(w, a)) * sum(m * v for m, v in zip(w, b))
        )

    cols = [[vector(col, s) for s in masks] for col in zip(*y)]
    xx, yy, zz = [[bilinear(u, u) for u in c] for c in cols]
    xy, xz, yz = [
        [[bilinear(u, v) for v in b] for u in a] for a, b in combinations(cols, 2)
    ]
    for i, j, k in product(masks, repeat=3):
        yield (xx[i], yy[j], zz[k], xy[i][j], xz[i][k], yz[j][k]), (i, j, k)


def solve(scatter, rt3):
    """Return three times each ordered moment via the traceless cubic."""
    a, b, c, x, y, z = scatter
    trace = a + b + c
    a, b, c = 3*a - trace, 3*b - trace, 3*c - trace
    x, y, z = 3*x, 3*y, 3*z
    u = (a*a + b*b + c*c + 2*(x*x + y*y + z*z)) // 6
    if u == 0:
        return (mp.mpf(2*trace),) * 3
    det = a*b*c + 2*x*y*z - a*z*z - b*y*y - c*x*x
    disc = 4*u**3 - det*det
    assert disc >= 0
    theta = mp.atan2(mp.sqrt(disc), det) / 3
    co, si = mp.cos_sin(theta)
    r = mp.sqrt(u)
    h1 = 2*r*co
    h2 = r*(rt3*si - co)
    return 2*trace - h1, 2*trace - h2, 2*trace + h1 + h2


def polynomial(scatter, scale):
    a, b, c, x, y, z = scatter
    p, q, r = b+c, a+c, a+b
    return (
        (p+q+r)*scale,
        (p*q + q*r + p*r - x*x - y*y - z*z) * scale**2,
        (p*q*r - p*z*z - q*y*y - r*x*x - 2*x*y*z) * scale**3,
    )


def strict_count(coefficients, s, above):
    """All roots are real. Sign variations count strict shifts including multiplicity."""
    t, u, v = coefficients
    a = t - 3*s
    b = u + s*(3*s - 2*t)
    c = v - s*(u - s*(t-s))
    if above:
        a, c = -a, -c
    last, count = False, 0
    for x in (a, b, c):
        if x:
            neg = x < 0
            count += last != neg
            last = neg
    return count


def central(w, y):
    """Use exact pairwise differences for the bisection check."""
    edges = list(combinations(range(len(w)), 2))
    def cross(a,b):
        return sum(w[i]*w[k]*(y[i][a]-y[k][a])*(y[i][b]-y[k][b]) for i,k in edges)
    return (cross(0,0), cross(1,1), cross(2,2), cross(0,1), cross(0,2), cross(1,2))


def roots(w, y):
    eq = polynomial(central(w, y), ROOT_SCALE)
    for j in AX:
        a, b = 0, eq[0]+1
        while b - a > 1:
            mid = (a+b)//2
            if strict_count(eq, mid, False) <= j:
                a = mid
            else:
                b = mid
        assert a > 0 and strict_count(eq,a,False) <= j < strict_count(eq,b,False)
        yield a


def move(y, key, denominator=1, numerator=1):
    return [[v*denominator + (numerator if (key[j] >> i) & 1 else -numerator)
             for j,v in enumerate(row)] for i,row in enumerate(y)]


def certify(w, y, peaks, axis, lower_tick, upper_tick, ticks):
    """Prove a 10^-48 enclosure on each axis, independent of the package bounds."""
    ref = list(roots(w, y))
    tests = []
    for j, (value, side, key) in enumerate(peaks):
        center = F(number(value))*ERR_SCALE
        assert center.denominator == 1
        lo, hi = int(center)-ERR_RADIUS, int(center)+ERR_RADIUS
        # The reported vertex yields an error strictly greater than lo/R.
        at_vertex = polynomial(central(w, move(y, key)), ROOT_SCALE*ERR_SCALE)
        if side == "high":
            assert strict_count(at_vertex, (ERR_SCALE + lo)*(ref[j]+1), True) >= 3-j
        else:
            assert strict_count(at_vertex, (ERR_SCALE - lo)*ref[j], False) >= j+1
        # At every vertex, require both moment inequalities for this ordered axis.
        tests.append(((ERR_SCALE-hi)*(ref[j]+1), True, 3-j))
        tests.append(((ERR_SCALE+hi)*ref[j], False, j+1))
        if j == axis:
            assert lower_tick*ERR_SCALE < lo*ticks < hi*ticks < upper_tick*ERR_SCALE
    verified = 0
    D = ROOT_SCALE * ERR_SCALE
    for scatter, mask in scatter_matrices(w, y, pairwise=True):
        c = polynomial(scatter, D)
        for shift, above, required in tests:
            if strict_count(c, shift, above) < required:
                raise ArithmeticError((mask, shift, above, required))
        verified += 1
    return verified


def enumerate_one(job):
    ident, w, y, lower_tick, upper_tick, ticks = job
    mp.mp.dps = DPS
    mins, maxs = [mp.inf]*3, [-mp.inf]*3
    low_keys, high_keys = [None]*3, [None]*3
    rt3 = mp.sqrt(3)
    seen = 0
    for values, key in scatter_matrices(w, y, pairwise=False):
        v = solve(values, rt3)
        for j in AX:
            if v[j] < mins[j]:
                mins[j], low_keys[j] = v[j], key
            if v[j] > maxs[j]:
                maxs[j], high_keys[j] = v[j], key
        seen += 1
    assert seen == 1 << (3*len(w)) and mins[0] > mp.mpf("1e-9")*maxs[2]
    with mp.workdps(100):
        base = eigen(w, y)
        diff = mp.mpf("0")
        peaks = []
        for j in AX:
            options = []
            for side, raw, key in (("low",mins[j],low_keys[j]), ("high",maxs[j],high_keys[j])):
                ev = eigen(w, move(y,key))[j]
                diff = max(diff, abs(raw/(3*ev)-1))
                options.append((abs(ev/base[j]-1), side, key))
            peaks.append(max(options))
        assert diff < mp.mpf("1e-56")
        axis = max(AX, key=lambda j: peaks[j][0])
        checked = certify(w, y, peaks, axis, lower_tick, upper_tick, ticks)
        assert checked == seen
        print(ident, seen, "vertices checked twice", flush=True)
        return dict(vertices=seen, integer_vertices=checked,
                    vertex_max=number(peaks[axis][0]), peak_constant='ABC'[axis],
                    moment_direction=peaks[axis][1], eigsy_max_difference=number(diff),
                    **{f"{name}_vertex": number(peaks[j][0]) for j,name in enumerate("ABC")})
