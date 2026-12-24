"""Exact Schur certificate for the gap bound. No inputs or imports required."""

# W has arbitrary positive scale. H is in units of 1/U.
W_LEFT = [
    771230392, 665745772, 191670659, 156129886, 116632267, 93541493, 78034047,
    66923647, 58577084, 52079056, 46877703, 42620253, 39071339, 36067804,
    33492885, 31261000, 29307908, 27584455, 26052364, 24681478, 23447542,
    22331054, 21315972, 20389092, 19539442, 18757663, 18035919, 17367731,
    16747190, 16169408, 15629887, 15125008, 14651721, 14207257, 13788667,
    13393834, 13020947, 12668300, 12333952, 12016287, 11714617, 11427738,
    11159239, 10910637, 10672651, 10445400, 10228379, 10021299, 9822602,
    9632338, 9448387, 9264334, 9115176, 8974566, 8841889, 8718207, 8603558,
    8496448, 8397138, 8306594, 8226243, 8180233, 8139025, 8105421, 8090662,
]
H_LEFT = [
    2170580185, 1447053457, 262981179, 194325187, 113771226, 75125050,
    53109840, 39460276, 30439158, 24177667, 19659410, 16294425, 13722359,
    11712956, 10113648, 8820213, 7759486, 6878905, 6139928, 5513792, 4978669,
    4517761, 4117970, 3768963, 3462496, 3191935, 2951892, 2737943, 2546444,
    2374364, 2219172, 2078738, 1951247, 1835152, 1729141, 1632085, 1543004,
    1461046, 1385475, 1315656, 1251020, 1191063, 1135354, 1083243, 1034397,
    988646, 945751, 905488, 867662, 832101, 798718, 767077, 736911, 708164,
    680758, 654599, 629591, 605660, 582736, 560744, 539608, 518994, 498846,
    479250, 460155,
] + [450000] * 64
U = 100000
D = 2000 * 64**4  # fixed grid denominator, unrelated to the ruler diameter
X = [1000 * i**4 for i in range(65)]
X += [D - x for x in X[-2::-1]]
P = X + [2 * D - x for x in X[-2::-1]]
W = W_LEFT + W_LEFT[-2::-1]
H = H_LEFT + H_LEFT[-2::-1]
CUTS = [t * (D // 1000) for t in (814, 390, 93)]
C = 3014000  # 30.14 times U


def conjugate(h):
    j = (h + U // 2) // U
    return 2 * j * h - U * j**2


K = [conjugate(h) for h in H]


def gcd(a, b):
    while b:
        a, b = b, a % b
    return a


# Common multiplier for interpolated values at integer grid positions.
M = 1
for x, y in zip(P, P[1:]):
    M = M * (y - x) // gcd(M, y - x)


def interp(knots, vals, points):
    i = 0
    out = []
    for x in points:
        while x > knots[i + 1]:
            i += 1
        a, b = knots[i:i+2]
        assert a <= x <= b and M % (b - a) == 0
        out.append(((b - x) * vals[i] + (x - a) * vals[i + 1]) * (M // (b - a)))
    return out


def band(x, radius):
    # 6 D M^2 times the integral of W on the clipped interval.
    a, b = max(0, x - radius), min(D, x + radius)
    pts = [a] + [v for v in X if a < v < b] + [b]
    vals = interp(X, W, pts)
    return 3 * M * sum((r - l) * (u + v) for l, r, u, v in zip(pts, pts[1:], vals, vals[1:]))


def weighted(x):
    # 6 D M^2 U times integral K(x+y)W(y) dy, exactly on the joint mesh.
    pts = sorted(set(X + [z - x for z in P if x < z < x + D]))
    w = interp(X, W, pts)
    k = interp(P, K, [z + x for z in pts])
    total = 0
    for j, (l, r) in enumerate(zip(pts, pts[1:])):
        a, b = w[j:j+2]
        c, d = k[j:j+2]
        total += (r - l) * ((2*a + b)*c + (a + 2*b)*d)
    return total


def schur():
    assert X[0] == 0 and X[-1] == D and P[-1] == 2 * D
    assert len(W) == len(X) == 129 and len(H) == len(K) == len(P) == 257
    assert all(a < b for a, b in zip(P, P[1:]))
    assert all(a >= b > 0 for a, b in zip(W_LEFT, W_LEFT[1:]))
    assert min(H) * 2 == 9 * U and min(K) == 20 * U
    assert min(K) + C >= 4 * len(CUTS) * U
    assert D % 1000 == 0 and D > CUTS[0] > CUTS[1] > CUTS[2] > 0
    for j in range(1, len(K) - 1):
        assert ((K[j] - K[j - 1]) * (P[j + 1] - P[j])
                <= (K[j + 1] - K[j]) * (P[j] - P[j - 1]))
    # A6 = 6 D M^2 U times the Schur row bound.
    twice_h = sum((y - x)*(a + b) for x, y, a, b in zip(P, P[1:], H, H[1:]))
    A6 = 6 * M**2 * (2 * twice_h - U * sum(2*j*d for j, d in enumerate(CUTS, 1)))
    assert A6 * 838860800000 == 44439307378739 * (6 * D * M**2 * U)
    total = band(0, D)
    integ = [weighted(x) for x in X]
    strips = [[band(x, d) for x in X] for d in CUTS]
    slack = []
    for i in range(len(X) - 1):
        sub = 4 * U * sum(min(v[i], v[i+1]) for v in strips)
        for j in (i, i+1):
            slack.append(A6 * W[j] - integ[j] + sub - C * total)
    assert len(slack) == 256 and min(slack) > 0
    floor = (min(slack) + C * total) * 1000000 // (U * total)
    assert min(slack) * 1000000 > 151 * U * total
    print('Schur: 256 endpoint inequalities; certified bound in millionths:', floor)


def finite():
    count = 0
    for mask in range(1 << 13):
        a = [j for j in range(13) if mask & (1 << j)]
        n = len(a)
        s = sorted({x + y for x in a for y in a})
        if n < 2 or len(s) != n * (n + 1) // 2:
            continue
        count += 1
        d = {x - y for x in a for y in a if x != y}
        assert len(d) == n * (n - 1)
        gaps = [v-u for u, v in zip(s, s[1:])]
        penalty = sum((4-z)*(5-z) for z in gaps if z < 4)
        pairs = sum(2*(4-v+u) for u in s for v in s if 0 < v-u < 4)
        assert penalty >= pairs
        windows = [sum(i+j in d for j in range(4)) for i in range(-16, 14)]
        corr = sum(k * (k-1) for k in windows)
        assert corr == sum(2*(4-v+u) for u in d for v in d if 0 < v-u < 4)
        assert 4 * pairs >= corr
    print('Small Sidon sets checked:', count)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    schur()
    finite()
