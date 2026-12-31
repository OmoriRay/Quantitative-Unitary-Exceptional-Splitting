"""Finite checks for Quantitative exceptional elliptic factors. Python 3.11+."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd, isqrt, log, prod
from time import perf_counter


class Mismatch(AssertionError):
    pass


def check(condition, *case):
    global checks
    if not condition:
        raise Mismatch(*case)
    checks += 1


def vp(x, p):
    v = 0
    while x and x % p == 0:
        x //= p
        v += 1
    return v if x else float("inf")


def det(matrix):
    # Fraction-free elimination, including row exchanges.
    a = [list(row) for row in matrix]
    sign = prev = 1
    for i in range(len(a) - 1):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            sign *= -1
        for row in a[i+1:]:
            for k in range(i+1, len(a)):
                row[k] = (row[k]*a[i][i] - row[i]*a[i][k]) // prev
        prev = a[i][i]
    return sign*a[-1][-1]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def diag(values):
    return [[v if i == j else 0 for j in range(len(values))]
            for i, v in enumerate(values)]


def multiply(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def R(t, k):
    return sum(t**i for i in range(k+1))


def convolve(x, y):
    out = [0]*len(x)
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                out[(i+j) % len(out)] += a*b
    return out


def hermitian_density():
    # Precision 3 resolves every prescribed nonzero residue. Each mask
    # records which components have already acquired a unit coordinate.
    for q, split in product((2, 3, 5, 7), (False, True)):
        m = q**3
        full = 3 if split else 1
        hist = [[0]*m for _ in range(full+1)]
        for a, b in product(range(m), repeat=2):
            if split:
                norm = a*b
                mask = int(bool(a % q)) + 2*bool(b % q)
            else:
                # X^2+X+1 at 2, X^2-u for a nonsquare u otherwise.
                norm = a*a+a*b+b*b if q == 2 else a*a-{3: 2, 5: 2, 7: 3}[q]*b*b
                mask = int(bool(a % q or b % q))
            hist[mask][norm % m] += 1
        counts = hist
        for n in range(1, 7):
            if n > 1:
                nxt = [[0]*m for _ in hist]
                for i, x in enumerate(counts):
                    for j, y in enumerate(hist):
                        z = nxt[i | j]
                        for k, c in enumerate(convolve(x, y)):
                            z[k] += c
                counts = nxt
            eps = 1 if split else (-1)**n
            unit = 1-F(eps, q**n)
            t = F(eps, q**(n-1))
            for k in range(3):
                residues = [i for i in range(1, m) if vp(i, q) == k]
                scale = m**(2*n-1)
                primitive = unit*(1 if not k else 1-t if split else 1+t)
                check(all(sum(c[i] for c in counts) == unit*R(t, k)*scale
                          for i in residues), q, split, n, k, "total")
                check(all(counts[full][i] == primitive*scale for i in residues),
                      q, split, n, k, "primitive")


def basis_products(squares):
    # Ordered monomial basis: e_i^2 = Q(e_i), e_j e_i = -e_i e_j for j > i.
    for i, j in product(range(len(squares)), repeat=2):
        if i == j:
            yield i, j, 0, squares[i]
        else:
            yield i, j, (1 << i) | (1 << j), 1 if i < j else -1


def clifford_extraction():
    for n in range(3, 8):
        # Generator 2j is e_j and 2j+1 is i e_j. The negative line is j=0.
        def act(g, mask):
            j, imag = divmod(g, 2)
            bit = 1 << j
            z = 1j if imag else 1
            if mask & bit:
                z = z.conjugate() * (-1 if j == 0 else 1)
            return mask ^ bit, (-1)**((mask & (bit-1)).bit_count())*z

        def compose(g, h, mask):
            mid, x = act(h, mask)
            end, y = act(g, mid)
            return end, x*y

        for g in range(2*n):
            check(act(g, 0) == (1 << (g//2), 1j**(g % 2)), n, g)
        for g, h, word, coeff in basis_products([-1, -1]+[1]*(2*n-2)):
            if g < h:
                continue  # Test each anticommutator once, in reverse order.
            def relation(mask):
                i, a = compose(g, h, mask)
                if not word:
                    return (i, a) == (mask, coeff)
                j, b = compose(min(g, h), max(g, h), mask)
                return i == j and a == coeff*b and b != 0
            check(all(map(relation, range(1 << n))), n, g, h)
        for mask in range(1 << n):
            end, z = compose(0, 1, mask) if mutant == 2 else compose(1, 0, mask)
            expected = -1j if mask & 1 else 1j
            check((end, z, z.conjugate()) == (mask, expected, -expected), n, mask)


def quadratic_product(z, w, u, m):
    # Coordinates in (Z/m)[theta] with theta^2 = u a nonsquare modulo p.
    a, b = z
    x, y = w
    return (a*x+u*b*y) % m, (a*y+b*x) % m


def conjugate(z, m):
    x, y = z
    return (x, y % m) if mutant == 12 else (x, -y % m)


def inert_crystal():
    for p, u in ((3, 2), (7, 3)):
        check(pow(u, (p-1)//2, p) == p-1, p, "nonsquare")
    for n, p in product(range(3, 6), (3, 7)):
        r = n-1
        fa, f0 = diag([p]*r+[1]), p
        check((vp(det(fa), p), vp(f0, p), vp(det(fa), p)-n*vp(f0, p)) ==
              (r, 1, -1), n, p)
        for s in range(1, 5):
            # A diagonal semilinear example over unramified W/p^(2s+2).
            # Since theta^p = -theta mod p, sigma(theta) lifts to -theta.
            m = p**(2*s+2)
            u = {3: 2, 7: 3}[p]
            plus_z = [(1, 1)]*r+[(p**s, p**s)]
            minus_z = [(1, m-1)]*r+[(p**(s-1), m-p**(s-1))]
            gram_det = (1, 0)
            semilinear = True
            for i, (x, y) in enumerate(zip(plus_z, minus_z, strict=True)):
                lhs = quadratic_product(y, (f0, 0), u, m)
                rhs = quadratic_product((fa[i][i], 0), conjugate(x, m), u, m)
                semilinear &= lhs == rhs != quadratic_product((fa[i][i], 0), x, u, m)
                gram_det = quadratic_product(gram_det, quadratic_product(x, y, u, m), u, m)
            check(semilinear and gram_det == ((1-u)**n*p**(2*s-1) % m, 0)
                  and vp(gram_det[0], p) == 2*s-1, "twisted determinant", n, p, s)
            # Rational columns are fixed by sigma. Include non-sharp lifts.
            for extra in (0, 1):
                plus = diag([p**extra]+[1]*(r-1)+[p**s])
                plus[0][-1] = 2
                minus = [[a//f0 for a in row] for row in multiply(fa, plus)]
                t = multiply(list(zip(*minus)), plus)
                bound = 2*s if mutant == 1 else 2*s-1
                check(vp(det(minus), p) == vp(det(plus), p)-1 and
                      det(t) == p**(2*(s+extra)-1) and det(t) % p**bound == 0,
                      n, p, s, extra)


def split_crystal():
    for p, s in product((3, 5), range(1, 5)):
        m = p**s
        u = 2
        indices = {}
        for z in ((0, 1), (1, 0), (1, 2), (m-1, m-2)):
            x, y = z
            check(conjugate(z, m) == (x, (m-y) % m), "conjugation", p, s, z)
            for a, b in ((0, 1), (2, 1), (1, m-1)):
                # ell(alpha z) = bar(alpha) ell(z), with ell(z) = bar(z).
                lhs = conjugate(quadratic_product((a, b), z, u, m), m)
                rhs = quadratic_product((a, m-b), conjugate(z, m), u, m)
                check(lhs == rhs, "conjugate linear", p, s, z, a, b)
        for a in (1, 2, 3):
            # Minus is ignored at split p. Inert conjugation negates
            # the second coordinate in a trace-zero integral basis.
            split = {p**a*x % m for x in range(m)}
            inert = {conjugate(z, m) for z in product(split, repeat=2)}
            indices[a] = len(split), len(inert)
        for exponents in ((1,), (1, 2), (1, 1, 3), (2, 3)):
            observed = tuple(prod(indices[a][j] for a in exponents) for j in (0, 1))
            length = sum(max(0, s-a) for a in exponents)
            check(observed == (p**length, p**(2*length)), p, s, exponents)
    for n in range(3, 9):
        # Matrices of split Frobenius on target and both source orientations.
        target = (diag([3]*(n-1)+[1]), diag([1]*(n-1)+[3]))
        for c in (1, 3):
            source = (diag([c]*n), diag([3//c]*n))
            check([vp(det(t), 3) for t in target] == [n-1, 1] and
                  all(vp(det(a), 3) != vp(det(b), 3) for a, b in zip(target, source)),
                  "split slopes", n, c)
        for q in (3, 7):
            for k in range(5):
                x, y = [1]+[0]*(n-1), [q**k, 1]+[0]*(n-2)
                check(dot(x, y) == q**k and gcd(q, *x) == gcd(q, *y) == 1, n, q, k)
            for a, b in ((q, 1), (1, q), (q, q)):
                x, y = [a]*n, [b]*n
                kernel = [(u, v) for u, v in product(range(q), repeat=2)
                          if all(u*z % q == 0 for z in x) and all(v*z % q == 0 for z in y)]
                check(len(kernel) == gcd(q, *x)*gcd(q, *y) > 1, n, q, a, b)


def gram_trace():
    for D, t in product((3, 4, 7), range(1, 6)):
        # theta^2 = b theta - c. Hermitian tridiagonal with theta
        # above the diagonal. Its determinant satisfies a continuant.
        b = D % 2
        c = (D+b*b)//4
        base = [[2, b], [b, 2*c]]
        upper = multiply([[0, 1], [-c, b]], base)
        gram = diag([0]*(2*t))
        prev, herm = 0, 1
        for i in range(t):
            prev, herm = herm, (4+i)*herm-c*prev
            for j, k in product(range(2), repeat=2):
                u, v = 2*i+j, 2*i+k
                gram[u][v] = (4+i)*base[j][k]
                if i+1 < t:
                    gram[u][v+2] = gram[v+2][u] = upper[j][k]
        trace = det(gram)
        volume = trace if mutant == 3 else isqrt(trace//D**t)
        check(trace == D**t*herm**2 and volume == herm, D, t)

    # At 7 the two opposite norm lines glue along (delta/7,delta/7).
    # In the basis 1,theta, delta=2 theta-1. The third line remains.
    block = [[2, 1], [1, 4]]
    old = [[block[i % 2][j % 2]*(1 if i < 4 else -1) if i//2 == j//2 else 0
            for j in range(6)] for i in range(6)]
    change = diag([7]*6)
    if mutant != 7:
        change[2] = [0, 0, -1, 2, -1, 2]
    raw = multiply(multiply(change, old), list(zip(*change)))
    enlarged = [[x//49 for x in row] for row in raw]
    check(all(x % 49 == 0 for row in raw for x in row) and
          all(row[i] % 2 == 0 for i, row in enumerate(enlarged)) and
          det(old) == 49*det(enlarged) == 7**3, "ramified maximal lattice")

    for r, p, s in product((2, 3), (3, 7), range(1, 5)):
        # A hyperbolic basis of U, then omega+p^s eta and p^s eta.
        # Shear every new column by previous ones, preserving prefix minors.
        size = 2*r+2
        plane = [[int(i ^ 1 == j) for j in range(size)] for i in range(size)]
        vectors = diag([1]*(2*r+1)+[p**s])
        vectors[-2][-1] = p**s
        for i in range(1, size):
            vectors[i] = [x+y for x, y in zip(vectors[i], vectors[i-1])]
        g = multiply(multiply(vectors, plane), list(zip(*vectors)))
        # Prefixes inside U need no p factor. Vary their basis independently.
        for t in range(1, 2*r+1):
            if (p, s) != (3, 1):
                break
            prefix = [row[:] for row in vectors[:t]]
            if t % 2:
                prefix[-1][t] = r
            minor = multiply(multiply(prefix, plane), list(zip(*prefix)))
            check(abs(det(minor)) == (2*r if t % 2 else 1), r, t)
        for t in (size-1, size):
            value = abs(det([row[:t] for row in g[:t]]))
            factor = 2 if t % 2 and mutant != 10 else 1
            # A weaker divisor also divides. Test exact sharpness.
            check(value == factor*p**(s*max(0, t-2*r)), r, p, s, t)


def ideal_sieve():
    check(R(F(1, 4), 0) == 1 and R(F(1, 4), -1) == R(F(1, 4), -2) == 0,
          "density endpoints")
    for n, q, k in product(range(3, 9), (2, 3, 5, 7, 11), range(1, 10)):
        u = F(1, q**(n-1))
        t = (-1)**n*u
        check(R(t, k)-u*u*R(t, k-2) == (1+t), "inert", n, q, k)
        singles = 1 if mutant == 6 else 2
        check(R(u, k)-singles*u*R(u, k-1)+u*u*R(u, k-2) == (1-u),
              "split", n, q, k)
    # Isolate prescriptions at 3 and 7, with no auxiliary exclusions.
    top = 2*10**6//21
    free = bytearray([1])*(top+1)
    for j in range(2, isqrt(top)+1):
        free[j*j::j*j] = bytes(top//(j*j))
    for y, expected in ((10**4, 189), (10**5, 1902), (10**6, 18995)):
        sample = [21*t for t in range(y//21+1, 2*y//21+1) if free[t] and gcd(t, 21) == 1]
        check(len(sample) == expected and all(vp(m, 3) == vp(m, 7) == 1 for m in sample), y)
    # With k_3=0 and k_7=1, P is still 21 but P_k is only 7.
    sample = {7*t for t in range(1, 1001) if free[t] and gcd(t, 21) == 1}
    check(sample == {m for m in range(1, 7001) if vp(m, 3) == 0 and vp(m, 7) == 1
                     and free[m]}, "mixed zero prescription")
    # Both split ideals for Q(sqrt(-7)), h=1. Integral tail majorant.
    y = 2000
    primes = [q for q in range(2, 2*y+1) if chi(q) == 1 and
              all(q % j for j in range(2, isqrt(q)+1))]
    for r, cutoff in product((2, 3, 4), (10, 30, 100)):
        cost = sum(2*a**r*log(2*a) for q in primes if q > cutoff
                   for a in range(y//q+1, 2*y//q+1))
        check(0 < cost <= 2*(2*y)**(r+1)*log(2*y)/(r*cutoff**r), r, cutoff)


def degree_normalization():
    for q in (3, 5, 7):
        # Kernel index and pullback computed on rank-two Tate modules.
        for i, j in combinations_with_replacement(range(3), 2):
            u = diag([q**i, q**j])
            d = det(u)
            if i == j:
                check(vp(d, q) % 2 == 0, q, i)
            if i+j == 1:
                check(vp(d, q) % 2 == (0 if mutant == 4 else 1), q, i, j)
            for a in (1, q, q*q):
                pol = [[0, a], [-a, 0]]
                m = multiply(multiply(u, pol), u)[0][1]
                degree = det(pol)
                image = degree if mutant == 5 else a
                check(m == d*image and degree == a*a and vp(degree, q) != 1 and
                      (vp(m, q) != 1 or i != j or vp(image, q) == 1), q, i, j, a)


    # Enumerate possible kernel indices independently for hx and delta x.
    # Their pullback degrees must agree after division by the same a(C).
    for D, h in ((7, 7), (15, 15), (20, 10), (8, 4), (24, 12), (23, 1)):
        common = gcd(h*h, D)
        seen = {}
        for t in (1, 13, 17, 13*17):
            m = 11**2*t
            candidates = {h*h*m//d for d in divisors(h*h)}
            actual = {a for a in candidates if D*m % a == 0}
            check(actual == {m*u for u in divisors(common)}, "two pullbacks", D, h, m)
            for a in actual:
                recovered = a
                while (g := gcd(recovered, h)) > 1:
                    recovered //= g
                check(recovered == seen.setdefault(a, m) == m and vp(a, 11) == 2
                      and vp(a, 19) == 0 and vp(a, 2) <= max(1, vp(D, 2))
                      and all(vp(a, q) <= 1 for q in (3, 5, 7, 13, 17, 23)),
                      "degree recovery", D, h, a)


def coroots(kind, m):
    dim = m+1 if kind == "A" else m
    e = diag([1]*dim)
    def pair(i, j, sign):
        return [a+sign*b for a, b in zip(e[i], e[j])]
    simple = [pair(i, i+1, -1) for i in range(dim-1)]
    positive = [pair(i, j, -1) for i, j in combinations(range(dim), 2)]
    if kind != "A":
        positive.extend(pair(i, j, 1) for i, j in combinations(range(dim), 2))
        if kind == "D":
            simple.append(pair(-2, -1, 1))
        else:
            scale = 1 if kind == "B" else 2
            axes = [[scale*x for x in row] for row in e]
            positive.extend(axes)
            simple.append(axes[-1])
    lam = [sum(2*a[i]//dot(a, a) for a in positive) for i in range(dim)]
    for i, beta in enumerate(simple):
        check(dot(beta, lam) == (1 if mutant == 11 else 2), kind, m, i)


def cm_types():
    group, phi = set(range(1, 7)), {1, 2, 3}
    def translate(g, subset):
        return {g*x % 7 for x in subset}
    check({g for g in group if translate(g, phi) == phi} == {1}, "CM stabilizer")
    squares = {a*a % 7 for a in group}
    check((len(phi & squares), len(phi-squares)) == (2, 1), "signature")
    # All index-two subgroups and the two roots in the cyclotomic basis.
    subgroups = [set(h) for h in combinations(group, 3)
                 if all(translate(g, h) == set(h) for g in h)]
    check(subgroups == [squares], "unique quadratic subfield")
    delta = [0]+[1 if i in squares else -1 for i in range(1, 7)]
    square = convolve(delta, delta)
    check([x-square[-1] for x in square[:-1]] == [-7, 0, 0, 0, 0, 0] and
          translate(6, squares) == group-squares, "opposite roots")
    qualifying = set()
    for g in sorted(group):
        unseen = group.copy()
        orbits = []
        while unseen:
            x = min(unseen)
            orbit = set()
            while x not in orbit:
                orbit.add(x)
                x = g*x % 7
            unseen -= orbit
            orbits.append(orbit)
        slopes = sorted(F(len(o & phi), len(o)) for o in orbits for _ in o)
        degree_two = translate(g, squares) != squares
        if degree_two and slopes == [F(1, 2)]*6:
            qualifying.add(g)
        if g in (3, 5, 6):
            check(degree_two and slopes == [F(1, 2)]*6 and
                  orbits == ([{1, 6}, {2, 5}, {3, 4}] if g == 6 else [group]),
                  "inert supersingular", g)
        elif g == 1:
            check(not degree_two and slopes == [0]*3+[1]*3, "ordinary")
        else:
            check(slopes == [F(1, 3)]*3+[F(2, 3)]*3 and not degree_two,
                  "split nonordinary", g)
    delta = F(len(qualifying), len(group))
    check(qualifying == {3, 5, 6} and delta == F(1, 2) and 2*delta == 1, "CM density")
    for kind, m in product("ABCD", range(2, 9)):
        if kind != "D" or m >= 4:
            coroots(kind, m)


def chi(d):
    return (0, 1, 1, -1, 1, -1, -1)[d % 7]


def divisors(m):
    return [d for d in range(1, m+1) if m % d == 0]


def density7(n):
    # Over Z_7 complete the norm to x^2+7y^2 (rescale y).
    # Each opposite pair among the 7-scaled lines enlarges to a unit
    # hyperbolic plane. Remaining positive lines are anisotropic mod 7.
    # For n=5 the three positive lines left after cancellation split
    # as a hyperbolic plane and a line of nonsquare unit coefficient.
    unit = [1]*(n-1)+[-1, 1, -1]
    rem = [1]*(n-2)
    if len(rem) == 3:
        unit += [1, -1]
        rem = [-1]

    def histogram(coeff):
        h = [1]+[0]*6
        for a in coeff:
            counts = Counter(a*x*x % 7 for x in range(7))
            h = convolve(h, [counts[i] for i in range(7)])
        return h

    tables = [(len(c), histogram(c)) for c in (unit, rem)]
    def alpha(m, side=0):
        dim, h = tables[side]
        # Singular solutions have all unit coordinates divisible by 7.
        # Divide by 7 and exchange the two blocks.
        if m % 7:
            return F(h[m % 7], 7**(dim-1)) if dim else F(0)
        return F(7, 7**dim)*(h[0]-1+alpha(m//7, 1-side))
    if mutant == 13:
        return lambda m: F(1)
    return alpha


def congruences7(n, precision):
    # Direct enumeration modulo 7^precision, independent of singular recursion.
    # Glue the opposite pair to two hyperbolic planes. The other lines
    # are x^2+7y^2. At n=5 the three scaled lines split off another plane
    # and leave the negative scaled line (determinant modulo squares).
    m = 7**precision
    h = [1]+[0]*(m-1)
    for _ in range(3 if n == 5 else 2):
        plane = Counter(x*y % m for x, y in product(range(m), repeat=2))
        h = convolve(h, [plane[t] for t in range(m)])
    for a in ([1, 1, 1, -7] if n == 5 else [1, 7]*(n-2)):
        line = Counter(a*x*x % m for x in range(m))
        h = convolve(h, [line[t] for t in range(m)])
    return [F(c, m**(2*n-1)) for c in h]


def periodic_surrogate(r, weights):
    # Repeat one finite sample. No uniform approximation to B is asserted.
    # Numerical sanity checks only for tuning and the limiting ratio.
    mean = sum((2/float(b))**(1/r) for b in weights)/len(weights)
    lo, hi = 0., .5
    for _ in range(60):
        u = (lo+hi)/2
        if mean*(u**(-1/r)+(1-u)**(-1/r)) > 1:
            lo = u
        else:
            hi = u
    check(abs(mean*(hi**(-1/r)+(1-hi)**(-1/r))-1) < 1e-10, r, "tuning")
    t = F(hi)
    period = len(weights)
    for scale in (40, 80, 160):
        # log_2(x) = limit. Bracket log_2(2a) by integers. Search with
        # rational weights using only integers, returning a count interval.
        limit = 10**scale
        def count(b, residue, upper_log):
            left, right = 0, 1
            def fits(a):
                log_bound = a.bit_length()+int(upper_log and (a & (a-1)) != 0)
                return b.numerator*a**r*log_bound <= limit*b.denominator
            while fits(right):
                right *= 2
            while right-left > 1:
                mid = (left+right)//2
                if fits(mid):
                    left = mid
                else:
                    right = mid
            return (left+period-1-residue)//period
        lower, upper = [sum(count(w*b/2, i, up) for w in (t, 1-t)
                            for i, b in enumerate(weights)) for up in (True, False)]
        check(0 < lower <= upper and 100*(upper-lower) < lower, r, scale, "bracket")
        target = (r*limit*log(2)/log(limit*log(2)))**(1/r)
        check(max(abs(c/target-1) for c in (lower, upper)) < (.01 if scale == 160 else .03),
              r, scale, "periodic ratio")


def height_barrier():
    limit = 350
    div = {m: divisors(m) for m in range(1, limit+1)}
    rho = {m: sum(map(chi, ds)) for m, ds in div.items()}
    # Count generators directly in Z[(1+sqrt(-7))/2].
    radius = 2*isqrt(limit)
    generators = {d: [] for d in div}
    for x, y in product(range(-radius, radius+1), repeat=2):
        d = x*x+x*y+2*y*y
        if d in generators:
            generators[d].append((x, y))
    norms = {d: len(z) for d, z in generators.items()}
    for m in div:
        check(norms[m] == 2*rho[m], "norm", m)
    inert = [p for p in range(2, 20000) if chi(p) == -1 and
             all(p % j for j in range(2, isqrt(p)+1))]

    def layers(a, d, j):
        p = inert[2*(a-1)+j]
        # Membership in p^(s-1) O_E reduces the norm by p^(2s-2).
        depths = range(1) if mutant == 14 else range(vp(d, p)//2+1)
        return sum(norms[d//p**(2*i)] for i in depths)

    check((inert[0], norms[9], layers(1, 9, 0)-norms[9], layers(1, 9, 0)) ==
          (3, 2, 2, 4), "p=3 d=9 depths")
    for m, ds in div.items():
        extra_weight = 1
        for d, j in product(ds, (0, 1)):
            a = m//d
            p = inert[2*(a-1)+j]
            extra = layers(a, d, j)-norms[d]
            depths = [vp(gcd(x, y), p) for x, y in generators[d]]
            if depths:
                check(extra == sum(depths) and all(p**(2*k) <= d for k in depths),
                      "generator depths", a, d, p)
            elif extra:
                raise Mismatch("spurious generator", a, d, p)
            extra_weight *= p**(2*extra)
        # Exponentiate the extra log weight and its divisor majorant.
        check(extra_weight <= prod(d**(4*len(div[d])) for d in ds),
              "two places, two units", m)
        for r in (2, 3, 4):
            # log2(d) <= bit_length(d). Sum tau(d) via d=ij and use
            # bit_length(ij) <= bit_length(i)+bit_length(j). Dyadic
            # blocks give sum bit_length(i)/i^2 <= 4 and zeta(2) <= 2.
            bound = sum(4*len(div[d])*d.bit_length()*(m//d)**r for d in ds)
            check((extra_weight-1).bit_length() <= bound <= 64*m**r, "O(m^r)", m, r)

    for r in (2, 3, 4):
        n = r+1
        alpha = density7(n)
        for precision in (1, 2, 3):
            hist = congruences7(n, precision)
            check(all(hist[m] == alpha(m) for m in range(1, len(hist))
                      if 1+2*vp(m, 7) <= precision), "congruences at 7", n, precision)
        if n == 3:
            check((hist[1], hist[7]) == (F(50, 49), F(2402, 2401)), "ramified witnesses")
        B = {}
        for m, ds in div.items():
            primes = [p for p in ds if p != 7 and len(div[p]) == 2]
            local = alpha(m)
            if m % 7 == 0 and mutant != 9:
                local -= F(alpha(m//7), 7**r)
            # Normalize C_* to 1 for the exact identity.
            B[m] = local*prod(1-F(1 if n % 2 else chi(p), p**r) for p in primes)
            C = alpha(m)*prod(R(F(chi(p)**n, p**r), vp(m, p)) for p in primes)
            # Exact H1 envelopes after replacing log(2a) by log(2m).
            # For H2 take the coefficient of log m from first layers.
            first = sum(layers(m//d, d, 0)*(m//d)**r for d in ds)
            # Bound both endpoints of the simplex of weights t_1+t_2=1.
            tuned = [sum(F(layers(m//d, d, j), 2)*B[m//d]*(m//d)**r
                         for d in ds) for j in (0, 1)]
            check(2*m**r <= first <= 16*m**r and 0 < min(tuned) <= max(tuned) <= 16*m**r and
                  F(1, 4) < B[m] < 3, r, m, "H1")
            leading = sum(B[m//d]*norms[d]*(m//d)**r/2 for d in ds)
            check(leading == C*m**r, r, m, "H2")
        periodic_surrogate(r, [1024*b for b in B.values()])


def weighted_matching():
    h, D = 6, 24
    factors = divisors(gcd(h*h, D))
    # Divide all weights by Y^r log Y. Places occur in pairs over a prime.
    for y in (20, 43, 100):
        norms = [m for m in range(y+1, 2*y+1) if gcd(m, h) == 1]
        edges = [(m, (i+j) % y, 1+(3*i+j) % 5, factors[(i+j) % len(factors)])
                 for i, m in enumerate(norms) for j in range(3)]
        total = sum(e[2] for e in edges)
        c1, c2 = [max(sum(e[2] for e in edges if e[k] == v)
                      for v in {e[k] for e in edges}) for k in (0, 1)]
        pairs = []
        while edges:
            m, w, _, u = edges[0]
            pairs.append((m, w, u))
            edges = [e for e in edges if e[0] != m and e[1] != w]
        check(len(pairs)*(c1+c2) >= total and
              len({m for m, _, _ in pairs}) == len({w for _, w, _ in pairs}) == len(pairs),
              y, "greedy")
        keep = {w//2: (m, u) for m, w, u in pairs}
        groups = {f: [m*u for m, u in keep.values() if f == u] for f in factors}
        degrees = {a for group in groups.values() for a in group}
        check(2*len(keep) >= len(pairs) and sum(map(len, groups.values())) == len(keep)
              and len(degrees) == len(keep)
              and max(map(len, groups.values()))*len(factors) >= len(keep), y, "partition")


def divided_powers():
    for p in (2, 3, 5, 7):
        for j in range(1, 13):
            k = 2**j
            v = sum(k//p**i for i in range(1, j+1))
            if p == 2:
                check(k-v > 1 if mutant == 8 else k-v == 1, p, k)
            else:
                check(all(s*k-v >= s+(k-1)*(s-F(1, p-1)) > s for s in (1, 2, 3)),
                      p, k)


def auxiliary_ideal_powers():
    for q in (2, 3, 5, 7):
        inert = [[2, 1], [1, 2]] if q == 2 else [[2, 0], [0, -2*{3: 2, 5: 2, 7: 3}[q]]]
        for split, gram in ((False, inert), (True, [[0, 1], [1, 0]])):
            powers = product(range(6), repeat=2) if split else ((e, e) for e in range(6))
            for a, b in powers:
                change = diag([q**b, q**a] if mutant == 28 else [q**a, q**b])
                exponent = (max(a, b) if mutant == 15 else a+b) if split else 2*a
                d = q**exponent
                raw = multiply(multiply(change, gram), change)
                scaled = [[F(x, d) for x in row] for row in raw]
                # Apply each prime ideal one step at a time. Norms alone
                # cannot distinguish the two ordered split components.
                for x, y in ((1, 0), (0, 1), (1, -2)):
                    u, v = x, y
                    for _ in range(a):
                        u *= q
                        if not split:
                            v *= q
                    if split:
                        for _ in range(b):
                            v *= q
                    def norm(s, t):
                        if split:
                            return s*t
                        if q == 2:
                            return s*s+s*t+t*t
                        return s*s-(2 if q < 7 else 3)*t*t
                    check([dot(row, (x, y)) for row in change] == [u, v] and
                          2*norm(u, v) == 2*d*norm(x, y) ==
                          sum(c*dot(row, (x, y)) for c, row in zip((x, y), raw)),
                          "ideal action", q, split, a, b, x, y)
                check(det(change) == d and scaled == gram and det(gram) % q and
                      F(det(raw), d*d) == det(gram), q, split, a, b)


def auxiliary_ramified_gluing():
    # Two opposite norm lines. Enumerate all numerator classes modulo ell
    # for vectors with denominator ell. T multiplies the second line by
    # a signed conjugate of the multiplier on the first, of common norm d.
    for ell in (3, 7):
        c = (ell+1)//4
        block = [[2, 1], [1, 2*c]]
        gram = [[(-1 if i >= 2 else 1)*block[i % 2][j % 2] if i//2 == j//2 else 0
                 for j in range(4)] for i in range(4)]
        delta = (-1, 2)
        glue = {tuple(t*x % ell for x in delta*2) for t in range(ell)}
        classes = list(product(range(ell), repeat=4))
        dual = {v for v in classes if all(dot(row, v) % ell == 0 for row in gram)}
        for a, b in ((1, 1), (2, 1), (1, 2)):
            d = a*a+a*b+c*b*b
            if d % ell == 0:
                continue
            sign = (-1)**b
            T = [[a, -c*b, 0, 0], [b, a+b, 0, 0],
                 [0, 0, sign*(a+b), sign*c*b], [0, 0, -sign*b, sign*a]]
            def transport(v):
                return tuple(dot(row, v) % ell for row in T)
            # The independently generated preimage uses adj(T)/d on
            # each block, with inverse d taken in the residue field.
            inv = pow(d, -1, ell)
            gen = [dot(row, delta)*inv for row in
                   ((a+b, c*b), (-b, a), (sign*a, -sign*c*b), (sign*b, sign*(a+b)))]
            expected = {tuple(t*x % ell for x in gen) for t in range(ell)}
            actual = dual if mutant == 16 else {v for v in classes if transport(v) in glue}
            check(multiply(multiply(list(zip(*T)), gram), T) ==
                  [[d*x for x in row] for row in gram] and len(dual) == ell**2 and
                  (0,)*4 in actual and actual == expected < dual and len(actual) == ell
                  and set(map(transport, actual)) == glue and
                  all(sum(x*dot(row, v) for x, row in zip(v, gram)) % (2*ell**2) == 0
                      for v in actual), ell, a, b)


def primitive_union_bound():
    for q, r, sign in product((2, 3, 5), range(2, 15), (-1, 1)):
        u = F(1, q**r)
        t = sign*u
        for k in range(1, 25):
            # Geometric series in closed form against direct summation.
            ratio = u*u*R(t, k-2)/R(t, k)
            limit = u*u if sign > 0 or mutant == 17 else u*u/(1-u)
            ok = ratio == u*u*(1-t**(k-1))/(1-t**(k+1)) and 0 <= ratio <= limit <= 2*u
            if sign > 0:
                split = 2*u*R(t, k-1)/R(t, k)
                ok &= split == 2*u*(1-t**k)/(1-t**(k+1)) <= 2*u
            if t == -F(1, 4) and k == 2:
                ok &= R(t, 2) == F(13, 16) and ratio == F(1, 13) > F(1, 16)
            check(ok, q, r, sign, k)
    check(F(355, 113)**2/4-F(3, 2) < F(968, 1000), "sieve margin")


def cm_dieudonne_blocks():
    # Exact Gaussian arithmetic at primes inert in Z[i]. Store matrices
    # as real and imaginary parts, so sigma negates the entire latter.
    for p in (3, 7, 11):
        A0 = [[0, -1], [p, 0]]
        A1 = [[0, -p], [1, 0]]
        if mutant == 31:
            A0[0][1], A1[0][1] = 1, p
        for i, A in enumerate((A0, A1)):
            # sigma fixes these integer entries. Simultaneous sign errors
            # in both blocks can preserve the intertwining equations.
            check(multiply(A, A) == diag([-p, -p]) and det(A) == p,
                  "CM Frobenius square", p, i)
            scale = p if i and mutant != 18 else 1
            # Exhaust diagonal solutions modulo p (also 9 at p=3).
            # Keep p*b = conjugate(a) without cancelling p modulo p^k.
            for m in ((p, p*p) if p == 3 else (p,)):
                k = p if i else 1
                solutions = {(u, v, s, t) for u, v, s, t in product(range(m), repeat=4)
                             if (u-k*s) % m == (v+k*t) % m == 0
                             and (p*s-(1 if i else p)*u) % m ==
                                 (p*t+(1 if i else p)*v) % m == 0}
                params = {(scale*x % m, scale*y % m, x, -y % m)
                          for x, y in product(range(m), repeat=2)}
                check(solutions == params, "CM solutions", p, i, m)
            unit = 2+i*p
            J = [[0, unit], [-unit, 0]]
            for x, y in ((1, 1), (2, -3), (0, 1), (p, p)):
                im = -y if mutant == 29 else y
                U, V = diag([scale*x, x]), diag([scale*im, -im])
                # Solve the scalar equations from the prescribed b, using
                # Gaussian integers (all components exactly representable).
                b = complex(x, -y)
                a = b.conjugate() if i == 0 else p*b.conjugate()
                check((complex(U[0][0], V[0][0]), complex(U[1][1], V[1][1])) == (a, b)
                      and a.conjugate() == (p if i else 1)*b
                      and unit*a*b == unit*p**i*(x*x+y*y),
                      "CM parameter", p, i, x, y)
                # Polarize det and X^t J X to recover imaginary parts.
                W = [[a+b for a, b in zip(s, t)] for s, t in zip(U, V)]
                def pairing(M):
                    return multiply(multiply(list(zip(*M)), J), M)[0][1]
                norm = p**i*(x*x+y*y)
                sigma_V = [[-entry for entry in row] for row in V]
                check(multiply(U, A0) == multiply(A, U) and
                      multiply(V, A0) == multiply(A, sigma_V) != multiply(A, V)
                      and det(U)-det(V) == norm and det(W) == det(U)+det(V)
                      and pairing(U)-pairing(V) == unit*norm and
                      pairing(W) == pairing(U)+pairing(V), p, i, x, y)


def cm_trace_covolume():
    for D, p in ((3, 5), (4, 7), (7, 3)):
        for n in range(3, 9):
            b, c = D % 2, (D+D % 2)//4
            def Q(v):
                return sum((p if j == n-1 else 1)*(x*x+b*x*y+c*y*y)
                           for j, (x, y) in enumerate(zip(v[::2], v[1::2])))
            basis = diag([1]*(2*n))
            G = [[Q([a+b for a, b in zip(v, w)])-Q(v)-Q(w) for v in basis] for w in basis]
            volume_sq = F(D**n*p*p, 1 if mutant == 19 else 4**n)
            check(det(G) == D**n*p*p and F(det(G), 2**(2*n)) == volume_sq, D, p, n)


def ramified_two():
    H = [[0, 1], [1, 0]]
    def Q(v):
        a, b, c, d = v
        return 2*(a*c+b*d)
    norms = set()
    for v in product(range(4), repeat=4):
        a, b, c, d = v
        pi_v = (a-b, a+b, c-d, c+d)
        norms.add(Q(v) % 4)
        check(Q(v) == dot([a, c], [c, a])+dot([b, d], [d, b]) and
              Q(pi_v) == 2*Q(v) and Q(pi_v) % 4 == 0, v)
    v = (1, 0, 1, 0)
    reduction = tuple((x+y) % 2 for x, y in zip(v[::2], v[1::2]))
    primitive_norms = {1, 3} if mutant == 20 else {2}
    check(det(H) == -1 and norms == {0, 2} and Q(v) == 2 and reduction == (1, 1)
          and Q(v) % 4 in primitive_norms, "even self-dual plane")


def medium_square_sieve():
    for q, split in product((2, 3, 5), (False, True)):
        # Enumerate one coordinate pair and accumulate independent
        # coordinates by cyclic convolution at both precisions.
        def hist(m):
            values = Counter((x*y if split else x*x+x*y+y*y if q == 2 else x*x-2*y*y) % m
                             for x, y in product(range(m), repeat=2))
            return [values[i] for i in range(m)]
        base, lifted = hist(q), hist(q*q)
        small, large = base, lifted
        if split:
            columns = Counter((x % q == 0, y % (q*q if mutant == 30 else q) == 0)
                              for x, y in product(range(q*q), repeat=2))
            both = columns[True, True]
            column = columns[True, False]+both
            other = columns[False, True]+both
        for n in range(2, 9):
            small, large = convolve(small, base), convolve(large, lifted)
            if n >= 3:
                # Nontrivial additive characters give +q per split plane
                # and -q per inert plane. Count both column loci separately.
                zeros = q**(2*n-1)+(q-1)*(q if split else -q)**n//q
                check(small[0] == zeros and
                      large[0] == (zeros+q-1)*q**(2*n-1) and
                      (not split or (column**n == other**n == q**(3*n)
                                     and both**n == q**(2*n))),
                      "square classes", q, split, n)
                count = (small[0]-1)*q**(2*n-1)+q**(2*n)
                check(large[0] == count <= 2*q**(4*n-2) and
                      (not split or column**n == q**(3*n) <= q**(4*n-2)), q, split, n)
    for n in range(3, 101):
        eta, beta = F(1, 8*n), F(n-1, 2*n)
        exponent = 4*n if mutant == 21 else 4*n-2
        check(eta < beta and (4*n-1)*eta < n-1 and 2*eta < beta and
              all(q**exponent*F(1, q*q)**(2*n-1) == 1 for q in (2, 3, 5)), n)


def crt_tail_balance():
    lower = F(1)
    for j in range(1, 501):
        T = 2*j+1
        lower *= F(2*j, T)
        # Square the guaranteed main term to compare exactly. The
        # tail constant 31 is absorbed by T=1001, even at unit scale.
        guarantee_sq = F(1, T*T if mutant == 22 else T)
        check(lower**2 >= guarantee_sq, T)
    check(guarantee_sq > F(31, T)**2, "CRT versus tail", T)


def cm_matching():
    for y in (20, 50, 100):
        primes = [p for p in range(3*y+1, 4*y+1) if chi(p) == -1 and
                  all(p % d for d in range(2, isqrt(p)+1))]
        # Synthetic surviving maps. Read degrees from the alternating
        # form on the elliptic source and branch over rational primes.
        edges = Counter()
        maps = {}
        for p in primes:
            for x, z in product(range(1, isqrt(2*y)+1), repeat=2):
                # The identity component makes the map primitive.
                m = 1+x*x+x*z+2*z*z
                if (y < m <= 2*y and gcd(m+p, 5) == 1 and
                        all(m % (d*d) for d in range(2, isqrt(m)+1))):
                    edges[p, m] += 1
                    maps[p, m] = [[1, 0], [0, 1], [x, -2*z], [z, x+z]]
        caps = [max(sum(w for e, w in edges.items() if e[i] == v) for v in {e[i] for e in edges})
                for i in (0, 1)]
        total = sum(edges.values())
        pairs = []
        while edges:
            p, m = max(edges, key=edges.get)
            M = maps[p, m]
            J = [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]]
            form = multiply(multiply(list(zip(*M)), J), M)
            degree = det(form) if mutant == 23 else form[0][1]
            # Multiplication by p on the quadratic residue lattice.
            pairs.append((p, det(diag([p, p])), degree, m))
            edges = {e: w for e, w in edges.items() if p != e[0] and m != e[1]}
        check(len(pairs)*sum(caps) >= total > 0 and
              len({p for p, _, _, _ in pairs}) == len({a for _, _, a, _ in pairs}) == len(pairs)
              and all(3*y < p <= 4*y and nw == p*p <= 16*y*y and y < a == m <= 2*y
                      for p, nw, a, m in pairs), y)


def long_plateau_barrier():
    def nu(a):
        k = vp(a, 3)
        return 3*a+1 if k % 2 else 3**(k//2+1)*(a//3**k)

    indices = [nu(a) for a in range(1, 100001)]
    def recover(i):
        if i % 3:
            return (i-1)//3
        j = vp(i, 3)-1
        return i//3**(j+1)*9**j
    check(len(set(indices)) == 100000 and all(0 < i <= 3*a+1 and recover(i) == a
          for a, i in enumerate(indices, 1)), "injectivity")
    # r=2, C_*=1. Compare rounding via integer powers after clearing
    # denominators in B(a)*a^2*log(2a), including the ramified term.
    inert = [p for p in range(2, 2000) if chi(p) == -1 and
             all(p % j for j in range(2, isqrt(p)+1))]
    alpha = density7(3)
    # Recover B recursively from C via deconvolution, with direct counts
    # modulo 49 (v_7(a) <= 1) and two generators per principal ideal.
    residues = congruences7(3, 2)
    reps = Counter(x*x+x*y+2*y*y for x, y in product(range(-8, 9), repeat=2))
    recovered = {}
    for a in range(1, 25):
        N = inert[nu(a)-1]**2
        local = alpha(a)-(alpha(a//7)/(9 if mutant == 26 else 49) if a % 7 == 0 else 0)
        weight = local*a*a*prod(1-F(chi(p) if mutant == 27 else 1, p*p) for p in divisors(a)
                                if p != 7 and len(divisors(p)) == 2)
        coeff = residues[a]*sum(F(chi(d), d*d) for d in divisors(a))
        recovered[a] = coeff-sum(recovered[a//d]*F(reps[d], 2*d*d)
                                 for d in divisors(a) if d > 1)
        check(weight == recovered[a]*a*a, "plateau coefficient", a)
        length = 1 if mutant == 24 else max(1, round(float(weight)*log(2*a)/(2*log(N))))
        target = (2*a)**weight.numerator
        base = N**weight.denominator
        # Count the two units of norm one through the first obstruction.
        p = isqrt(N)
        initial = sum(2 for s in range(1, length+2) if p**length % p**s == 0)
        check(initial == 2*length and (length == 1 or base**(initial-1) <= target)
              and target <= base**(initial+1), "rounded layers", a, length)
    norms = {x*x+x*y+2*y*y for x, y in product(range(-27, 28), repeat=2)}-{0}
    for a in range(1, 1001):
        if vp(a, 3) % 2 == 0:
            def valid(d):
                m = a*d
                j, parity = divmod(vp(m, 3), 2)
                return parity == 0 and nu(a)*3**j <= 3*m
            check(all(map(valid, norms)), "inert support", a)


def green_branch_normalization():
    # Signed linear equations multiply to -t^2. Track coefficients of
    # -log|t|^2, using the hypergeometric series recurrence independently.
    branches = [u for u in range(-3, 4) if u*u == 9]
    equation = [1]
    for u in branches:
        equation = [0]+[x*u//3 for x in equation]
    check(branches == [-3, 3] and equation == [0, 0, -1], "local equation")
    order = len(equation)-1
    for k in range(3, 16):
        coeff = F(1)
        tail = []
        for j in range(32):
            tail.append((j+k-1)*coeff)
            coeff *= F(j+k-1, j+k)
        singular = sum(F(2, k-1)*tail[-1] for _ in branches)
        squared = F(order, singular)
        arithmetic = F(1, 2)
        kappa = F(1, 2) if mutant == 25 else squared*arithmetic
        check(set(tail) == {k-1} and singular == 4 and squared == F(1, 2)
              and kappa == F(1, 4), k)


def matrix_rank(rows):
    basis = {}
    for row in rows:
        v = list(map(F, row))
        for i in range(len(v)):
            if v[i]:
                if i not in basis:
                    basis[i] = [x/v[i] for x in v]
                    break
                v = [x-v[i]*y for x, y in zip(v, basis[i])]
    return len(basis)


def projective_cycles():
    # U^3=-I, S U S=U^-1. Use the full block matrix as an independent
    # check on the ordered return and its projective exponent.
    unit = diag([1, 1])
    u, s = [[0, -1], [1, 1]], [[0, 1], [1, 0]]

    def cyclic(blocks):
        d, f = len(blocks[0]), len(blocks)
        return [[blocks[j//d][i % d][j % d] if i//d == (j//d+1) % f else 0
                 for j in range(d*f)] for i in range(d*f)]

    def power(a, k):
        b = diag([1]*len(a))
        for _ in range(k):
            b = multiply(a, b)
        return b

    def scalar(a):
        return a == diag([a[0][0]]*len(a))

    def adjoint(g):
        (a, b), (c, d) = g
        sign = det(g)  # All transitions are unimodular.
        inverse = [[d*sign, -b*sign], [-c*sign, a*sign]]
        columns = []
        for v in ([[0, 1], [0, 0]], [[0, 0], [1, 0]], diag([1, -1])):
            (h, e), (t, _) = multiply(multiply(g, v), inverse)
            columns.append((e, t, h))
        return list(zip(*columns))

    def averaging(action, exponent, expected):
        n = len(action)
        identity = diag([1]*n)
        total, term = diag([0]*n), identity
        for _ in range(exponent - (mutant == 35)):
            total = [[x+y for x, y in zip(a, b)] for a, b in zip(total, term)]
            term = multiply(action, term)
        difference = [[x-y for x, y in zip(a, b)] for a, b in zip(action, identity)]
        check(term == identity and multiply(total, total) ==
              [[exponent*x for x in row] for row in total] and
              matrix_rank(total) == n-matrix_rank(difference) == expected >= 1,
              "averaging", n, exponent, expected)

    for f in range(1, 4):
        for blocks in product((unit, u, s), repeat=f):
            g = cyclic(blocks)
            step = power(g, f)
            ret = unit
            for b in blocks:
                ret = multiply(ret, b) if mutant == 32 else multiply(b, ret)
            check(ret == [row[:2] for row in step[:2]], "cycle order", f)
            order = next(k for k in (1, 2, 3) if scalar(power(ret, k)))
            exponent = order if mutant == 33 else f*order
            result = power(g, exponent)
            check(result == diag([1]*(2*f)) if mutant == 34 else scalar(result),
                  "projective power", f, order)
            # A fixed tuple is determined by one vector centralizing ret.
            rank = 3 if scalar(ret) else 1
            averaging(cyclic(list(map(adjoint, blocks))), exponent, rank)
            if all(b == blocks[0] for b in blocks):
                # Diagonal Lie image with permutation of identical blocks.
                # Its fixed space can be smaller than for independent blocks.
                expected = rank if mutant == 36 else (3 if blocks[0] == unit else 1)
                averaging(adjoint(blocks[0]), exponent, expected)


def cm_residue_tail():
    # Regular X for S3 x C2. Frobenius swaps 0 and 1 and flips the
    # sign. Each two-cycle has one positive representative (a, 0).
    # Its transported minority embedding must be fixed by the swap.
    swap = (1, 0, 2)
    orbits = [{(i, 0), (swap[i], 1)} for i in range(3)]
    good = []
    for a in permutations(range(3)):
        phi = {(a[i], int(i == 2)) for i in range(3)}
        if mutant == 44 or all(len(o & phi) == 1 for o in orbits):
            good.append(a)
    check(good == [(0, 1, 2), (1, 0, 2)] and
          (int(bool(good)), len(good)) == (1, 2), "transported CM weights", good)

    # Inert Frobenius exchanges the two fibers over E. Relabel the
    # second fiber so the first transition is the identity.
    for n in range(1, 6):
        for perm in permutations(range(n)):
            action = list(range(n, 2*n))+list(perm)
            unseen, degrees = set(range(2*n)), []
            while unseen:
                j = min(unseen)
                f = 0
                while j in unseen:
                    unseen.remove(j)
                    j = action[j]
                    f += 1
                degrees.append(f//2 if mutant == 37 else f)
            d2 = sum(i == j for i, j in enumerate(perm))
            check(sum(degrees) == 2*n and all(f % 2 == 0 for f in degrees)
                  and degrees.count(2) == d2, "residue tower", perm)
            for p in (2, 5):
                for x in (p**2-1, p**2, p**4-1, p**4, p**6):
                    places = sum(p**f <= x for f in degrees)
                    leading = (int(bool(d2)) if mutant == 38 else d2)*(p*p <= x)
                    tail = sum(p**f <= x for f in degrees if f > 2)
                    allowed = p**4 < x if mutant == 39 else p**4 <= x
                    check(0 <= int(places > 0)-int(leading > 0) <=
                          places-leading == tail <= 2*n*allowed, "CM weights", perm, p, x)


def deletion_losses():
    # Discrete Abel summation with dyadic log weights, including the
    # upper boundary and jumps in both the weight and the prime count.
    primes = {p for p in range(2, 130) if chi(p) == -1 and
              all(p % d for d in range(2, isqrt(p)+1))}

    def weight(t):
        return F(t.bit_length(), t)

    direct = integral = count = 0
    for t in range(2, 130):
        count += t in primes
        if t in primes:
            direct += weight(t)
        boundary = 0 if mutant == 40 else count*weight(t)
        check(direct == boundary+integral, "partial summation", t)
        integral += count*(weight(t)-weight(t+1))

    # Fixed-place normalization at Y=2^j, with logarithms to base two.
    for j, r in product(range(2, 22), (2, 3, 5)):
        y = 2**j
        fixed = y**r*(j+1)**2+y**(r+1)
        total = y**(r+1)*(1 if mutant == 43 else j)
        check(F(fixed, total) == F((j+1)**2, y*j)+F(1, j), "fixed loss", j, r)

    # Saturate the depth budget s(a)=a^r in units of log(2Y).
    # A new minimum contributes only the increment in depth.
    for r, y in product((2, 3, 5), (32, 81, 256)):
        for b in (2, 3, 5, 8, 17, y):
            lower = F(y, b)
            depth = int(lower)**r
            cost = groups = 0
            while lower < 2*y:
                upper = min(2*lower, 2*y)
                subtotal = 0
                for a in range(int(lower)+1, int(upper)+1):
                    subtotal += (a**r-depth)*F(y, a)**r
                    depth = a**r
                check(subtotal <= (2*y)**r, "depth budget", r, y, b, lower)
                cost += subtotal
                lower, groups = upper, groups+1
            cap = (2*b-1).bit_length() - (mutant == 41)
            check(groups <= cap and cost <= cap*(2*y)**r, "dyadic cover", b)
            # On dyadic B the objective is 1/B + z log_2(2B).
            z = F(1, b)
            chosen = 2 if mutant == 42 else 1 << (b.bit_length()-1)

            def loss(k):
                return F(1, 2**k)+z*(k+1)

            check(loss(chosen.bit_length()-1) == min(map(loss, range(1, 12))),
                  "dyadic optimum", b)


def boundary_depths():
    # Q=x^2+p*y^2. At some depths the shortest vector can have nonunit
    # norm even though a longer unit-norm vector occurs in the same layer.
    for p, width, unit in ((2, 3, 3), (3, 5, 2), (5, 3, 2), (7, 3, 3)):
        bound = 100
        vectors = [(x, y) for x, y in product(range(-10, 11), repeat=2)
                   if 0 < x*x+p*y*y <= bound]
        # The torus point is (unit, unit^31), with no exact kernel here.
        # Direct valuations versus independent congruence layers.
        lengths = Counter()
        for x, y in vectors:
            m = x*x+p*y*y
            exponent = width*(2*x+2*p*31*y)
            check(exponent != 0, "infinite depth", p, x, y)
            lengths[m] += vp(pow(unit, abs(exponent))-1, p)
        layers = Counter()
        s = 1
        while True:
            modulus = p**s
            a = 1 if mutant == 45 else width
            base = pow(unit, a, modulus)
            layer = [(x, y) for x, y in vectors
                     if pow(base, 2*x, modulus)*pow(base, 62*p*y, modulus)
                     % modulus == 1]
            if not layer:
                break
            norms = [x*x+p*y*y for x, y in layer]
            eligible = [m for m in norms if mutant != 46 or m % p]
            check(eligible and min(eligible) == min(norms), "full minimum", p, s)
            if mutant == 47:
                norms = [x*x+p*y*y for x, y in layer if (x, y) > (0, 0)]
            layers.update(norms)
            s += 1
        check(lengths == layers, "signed depth sum", p)
        check(sum(v for m, v in lengths.items() if m % p)
              == sum(v for m, v in layers.items() if m % p), "coprime loss", p)


def boundary_sample():
    for n, discriminant, prescribed, scale in ((10, 7, 6, 9), (21, 8, 15, 5)):
        # A prescribed zero may share a prime with the bad modulus.
        mask = prescribed*discriminant*(1 if mutant == 48 else n)
        sample = {scale*t for t in range(1, 201) if gcd(t, mask) == 1
                  and all(t % (d*d) for d in range(2, isqrt(t)+1))}
        expected = set()
        for m in range(1, 201*scale):
            if gcd(m, n*discriminant) != 1:
                continue
            if any(vp(m, q) != vp(scale, q) for q in (2, 3, 5) if prescribed % q == 0):
                continue
            if all(m % (d*d) for d in range(2, isqrt(m)+1) if gcd(d, prescribed) == 1):
                expected.add(m)
        check(sample == expected and sample, "sample with prescribed zero", n)
    # A toy height with one boundary point over a prime of residue degree
    # two, then two places of relative ramification three and degree two.
    for width, order in ((1, 3), (5, 2)):
        beta = F(7, 3)
        local = 2*(11+order*width*beta)
        arch = sum(F(phi, 4) for phi in (7, 13, 7, 13))
        e = 1 if mutant == 49 else 3
        upstairs = 2*4*(3*11+e*order*width*beta)
        upstairs += 12*sum(F(phi, 2 if mutant == 50 else 4) for phi in (7, 13, 7, 13))
        check(upstairs == 12*(local+arch), "base change and metric", width)


NEW_SUITES = (auxiliary_ideal_powers, auxiliary_ramified_gluing, primitive_union_bound,
              cm_dieudonne_blocks, cm_trace_covolume, ramified_two, medium_square_sieve,
              crt_tail_balance, cm_matching, long_plateau_barrier, green_branch_normalization)
SUITES = (hermitian_density, clifford_extraction, inert_crystal,
          split_crystal, gram_trace, ideal_sieve, degree_normalization, cm_types,
          height_barrier, weighted_matching, divided_powers) + NEW_SUITES + (
          projective_cycles, cm_residue_tail, deletion_losses,
          boundary_depths, boundary_sample)
MUTATIONS = (inert_crystal, clifford_extraction, gram_trace,
             degree_normalization, degree_normalization, ideal_sieve, gram_trace,
             divided_powers, height_barrier, gram_trace, cm_types,
             split_crystal, height_barrier, height_barrier) + NEW_SUITES + (
             long_plateau_barrier, long_plateau_barrier, auxiliary_ideal_powers,
             cm_dieudonne_blocks, medium_square_sieve, cm_dieudonne_blocks,
             projective_cycles, projective_cycles, projective_cycles,
             projective_cycles, projective_cycles, cm_residue_tail,
             cm_residue_tail, cm_residue_tail, deletion_losses,
             deletion_losses, deletion_losses, deletion_losses, cm_residue_tail,
             boundary_depths, boundary_depths, boundary_depths,
             boundary_sample, boundary_sample, boundary_sample)

if __name__ == "__main__":
    start = perf_counter()
    checks = mutant = 0
    for suite in SUITES:
        before = checks
        suite()
        print(f"{suite.__name__}: {checks-before}")
    baseline = checks
    for mutant, suite in enumerate(MUTATIONS, 1):
        try:
            suite()
        except Mismatch as failure:
            print(f"Rejected mutation {mutant}: {suite.__name__} {failure.args}")
        else:
            raise AssertionError(f"Undetected mutation {mutant}")
    print(f"PASS: {baseline} assertions, {len(MUTATIONS)} mutations caught, "
          f"{len(SUITES)} suites in {perf_counter()-start:.3f}s")
