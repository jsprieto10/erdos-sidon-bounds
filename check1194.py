"""Integer certificates for the diameter and effective-support estimates."""

# Numerical data: J. Johnson, Long initial intervals in Sidon difference sets,
# Appendix A, version of 18 December 2026, Git tag unique-sums-and-sidon-sets-v1.
A = [
    100009874, 96971840, 94377152, 91509947, 88414485, 85246622, 82098702, 78968540,
    75863116, 72767596, 69677896, 66597510, 63531589, 60485081, 57459967, 54455783,
    51471548, 48507293, 45564629, 42646179, 39754513, 36891392, 34057695, 31253949,
    28480989, 25740292, 23033804, 20363465, 17730761, 15136616, 12581651, 10066621,
    7592726, 5161639, 2775260, 435387, -1856480, -4099103, -6291318, -8431856,
    -10519289, -12552128, -14528968, -16448556, -18309711, -20111146, -21851338,
    -23528533, -25140925, -26686884, -28165110, -29574596, -30914445, -32183624,
    -33380852, -34504622, -35553366, -36525614, -37420044, -38235402, -38970385,
    -39623581, -40193528, -40678871, -41078471, -41391375, -41616615, -41752960,
    -41798788, -41752178, -41611195, -41374213, -41040035, -40607757, -40076428,
    -39444744, -38710987, -37873278, -36929995, -35880051, -34722806, -33457610,
    -32083237, -30597641, -28998160, -27282299, -25448684, -23496627, -21426980,
    -19241143, -16933360, -14513420, -11969255, -9267834, -6565940, -3878917,
] + [0]*4 + [16135] + [0]*91 + [785724, 461155, 163072]


def fact(n):
    v = 1
    for a in range(2, n + 1):
        v *= a
    return v


def constants():
    # s = 4.9527, z^2 = s/4. Clear Taylor denominators using 27! * 40000^13.
    u = v = 0
    for j in range(14):
        z = (-49527)**j * 40000**(13-j) * fact(27)
        if j <= 12:
            u += z // fact(2*j+1)
        v += z // fact(2*j)
    assert u > v > 0
    c = 10920367
    assert 4 * 49527**2 * v * 10**12 > c**2 * 10000**2 * (u - v)
    assert c**2 * 10**30 > 962991**5 * (12 * 10**6)**2
    assert (c * 7423012801488)**2 * 10**30 > 965571**5 * (10**6 * 96**3 * A[0])**2
    print('Taylor and power comparisons: 10.920367, 0.962991, 0.965571')


def chebyshev():
    # Build T_j(1-2u) directly. Its constant term is one, so the rest
    # of its coefficients represent (T_j(1-2u)-1)/u.
    prev, cur = [1], [1, -2]
    out = [0] * (len(A) - 1)
    for a in A[1:]:
        assert cur[0] == 1
        for i in range(1, len(cur)):
            out[i-1] += a * cur[i]
        nxt = [0] * (len(cur) + 1)
        for i, x in enumerate(cur):
            nxt[i] += 2*x
            nxt[i+1] -= 4*x
        for i, x in enumerate(prev):
            nxt[i] -= x
        prev, cur = cur, nxt
    return out


def certify(b, depth):
    if min(b) > 0:
        return 1, depth
    assert depth < 18
    left, right = [], []
    for i in range(len(b)-1, -1, -1):
        left.append(b[0] << i)
        right.append(b[-1] << i)
        b = [x + y for x, y in zip(b, b[1:])]
    n, d = certify(left, depth+1)
    m, e = certify(right[::-1], depth+1)
    return n+m, max(d, e)


def fourier():
    assert len(A) == 195 and all(x >= 0 for x in A[96:])
    assert [i for i in range(96, 195) if A[i]] == [100, 192, 193, 194]
    assert A[0] + 2*sum(A[1:]) == 0
    p = chebyshev()
    assert p[0] == 2 * 7423012801488 == -2 * sum(j*j*a for j, a in enumerate(A))
    # Coefficients of (1+y)^d p(y/(1+y)) give the Bernstein ordinates
    # after dividing by binomial(d,i). Scale all ordinates by d!.
    d = len(p) - 1
    row = [p[-1]]
    choose = [1]
    for coef in p[-2::-1]:
        choose = [x + y for x, y in zip([0] + choose, choose + [0])]
        row = [x + coef * y for x, y in zip([0] + row, choose)]
    scaled = [v * fact(i) * fact(d-i) for i, v in enumerate(row)]
    pieces, depth = certify(scaled, 0)
    print('Positive Bernstein intervals:', pieces, 'maximum depth:', depth)


def finite():
    count = 0
    for mask in range(1 << 12):
        a = [i for i in range(12) if (mask >> i) & 1]
        k = len(a)
        distances = [i-j for i in a for j in a if i>j]
        for n in range(1,12):
            if distances.count(n) != 1:
                break
            count += 1
            w = [i*(n+1-i) for i in range(n+2)]  # twice the unnormalized parabola
            v = [sum(w[j-i] for i in a if 0 <= j-i <= n+1) for j in range(12+n+1)]
            energy = sum((x-y)**2 for x,y in zip(v,v[1:]))
            assert energy == 2*(k-1)*sum(w)
            assert sum(x*x for x in v) == sum(w)**2+(k-1)*sum(x*x for x in w)
            span = n+1+sum(min(y-x,n+1) for x,y in zip(a,a[1:]))
            assert span**5 * 10**30 > 962991**5 * (n*(n+1)*(n+2))**2
    print('Small exact-prefix cases:', count)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    constants()
    fourier()
    finite()
