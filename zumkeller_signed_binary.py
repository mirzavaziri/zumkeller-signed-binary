#!/usr/bin/env python3
"""Deciding the Zumkeller property for even numbers: independent checks.

A positive integer n is a Zumkeller number when its divisors split into two sets with equal sums.
For n = 2^a m with m odd and N = 2^(a+1) - 1, n is Zumkeller exactly when
    sum over d | m of s_d * d = 0   for some odd integers s_d with |s_d| <= N,
and the signed binary digits of the s_d give the two halves explicitly.

This script recomputes, from scratch and against plain brute force where feasible, the values that the
ZumSplit game (https://zumsplit.arith.land) relies on, and prints PASS or FAIL for each claim.
Python 3.8+, standard library only. Exit status 0 exactly when every check passes.

    python3 zumkeller_signed_binary.py          # all checks (about two minutes)
    python3 zumkeller_signed_binary.py --quick  # smaller ranges (under 30 seconds)
"""
import math
import sys
import time

T0 = time.time()
RESULTS = []


def check(name, ok, detail=''):
    RESULTS.append(bool(ok))
    print(('PASS' if ok else 'FAIL') + '  ' + name + (('   [' + detail + ']') if detail else ''), flush=True)


def section(title):
    print('\n== ' + title + '  (%.1f s)' % (time.time() - T0), flush=True)


# ------------------------------------------------------------------ arithmetic

def factor(n):
    """Prime factorization as a list of (p, e), p increasing (trial division)."""
    f = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            f.append((p, e))
        p += 1 if p == 2 else 2
    if n > 1:
        f.append((n, 1))
    return f


class Sieve:
    """Smallest prime factor table, for fast factorization of many small numbers."""

    def __init__(self, n):
        spf = list(range(n + 1))
        for i in range(2, int(n ** 0.5) + 1):
            if spf[i] == i:
                for j in range(i * i, n + 1, i):
                    if spf[j] == j:
                        spf[j] = i
        self.n = n
        self.spf = spf

    def factor(self, n):
        if n > self.n:
            return factor(n)
        f = []
        spf = self.spf
        while n > 1:
            p = spf[n]
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            f.append((p, e))
        return f


SIEVE = None


def fac(n):
    return SIEVE.factor(n) if SIEVE is not None else factor(n)


def divisors_f(f):
    ds = [1]
    for p, e in f:
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)


def divisors(n):
    return divisors_f(fac(n))


def sigma_f(f):
    s = 1
    for p, e in f:
        s *= (p ** (e + 1) - 1) // (p - 1)
    return s


def sigma(n):
    return sigma_f(fac(n))


def tau(n):
    t = 1
    for _, e in fac(n):
        t *= e + 1
    return t


def is_square(n):
    r = math.isqrt(n)
    return r * r == n


def odd_part(n):
    a = 0
    while n % 2 == 0:
        n //= 2
        a += 1
    return a, n


def abundant(n):
    return sigma(n) >= 2 * n


def primes_up_to(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, math.isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if s[i]]


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


# ------------------------------------------------------------------ brute force

def zum_brute(n):
    """Brute force: do the divisors of n split into two sets with equal sums? (subset-sum bitset)"""
    ds = divisors(n)
    s = sum(ds)
    if s % 2:
        return False
    t = s // 2
    mask = (1 << (t + 1)) - 1
    reach = 1
    for d in ds:
        reach = (reach | (reach << d)) & mask
        if reach >> t & 1:
            return True
    return False


def half_brute(n):
    """One half of a Zumkeller partition of n (a subset of the divisors with sum sigma(n)/2), or None."""
    ds = divisors(n)
    s = sum(ds)
    if s % 2:
        return None
    t = s // 2
    mask = (1 << (t + 1)) - 1
    layers = [1]
    for d in ds:
        layers.append((layers[-1] | (layers[-1] << d)) & mask)
    if not layers[-1] >> t & 1:
        return None
    half, x = [], t
    for i in range(len(ds), 0, -1):
        if not layers[i - 1] >> x & 1:
            half.append(ds[i - 1])
            x -= ds[i - 1]
    return sorted(half)


def bounded_sum(ds, L, target):
    """Is target = sum c_d d with every c_d in [0, L]? Bounded knapsack, binary splitting of L."""
    if target < 0:
        return False
    mask = (1 << (target + 1)) - 1
    reach = 1
    for d in ds:
        left, k = L, 1
        while left > 0:
            c = min(k, left)
            reach = (reach | (reach << (c * d))) & mask
            left -= c
            k *= 2
    return bool(reach >> target & 1)


def signed_zero_brute(M, L):
    """Is 0 = sum over d | M of s_d d with s_d odd, |s_d| <= L? (through S(M, L), odd L)"""
    s = sigma(M)
    if (L * s) % 2:
        return False
    return bounded_sum(divisors(M), L, L * s // 2)


# ------------------------------------------------------------------ signed binary expansion

def expand(s, a):
    """eps_0..eps_a in {+1, -1} with sum eps_i 2^i = s (s odd, |s| <= 2^(a+1) - 1)."""
    N = 2 ** (a + 1) - 1
    c = (s + N) // 2
    return [1 if (c >> i) & 1 else -1 for i in range(a + 1)]


def split_from_signs(a, m, s):
    """From odd s[d] (d | m) with sum s_d d = 0, the two halves of the divisors of 2^a m."""
    plus, minus = [], []
    for d in divisors(m):
        for i, e in enumerate(expand(s[d], a)):
            (plus if e > 0 else minus).append(d * 2 ** i)
    return sorted(plus), sorted(minus)


# ------------------------------------------------------------------ head and tail, decision procedure

def head_tail(m, L0, f=None):
    """Canonical decomposition of odd m w.r.t. L0: primes join the head K while p <= L0 sigma(K) + 1."""
    f = fac(m) if f is None else f
    K, sK, i = 1, 1, 0
    while i < len(f):
        p, e = f[i]
        if p > L0 * sK + 1:
            break
        K *= p ** e
        sK *= (p ** (e + 1) - 1) // (p - 1)
        i += 1
    return K, m // K, L0 * sK, f[i:]


def _G(A, M, lo, hi):
    """Least x >= 0 with lo <= (A x) mod M <= hi, or -1 (0 <= lo <= hi < M)."""
    if lo == 0:
        return 0
    A %= M
    if A == 0:
        return -1
    k = -(-lo // A)
    if k * A <= hi:
        return k
    y = _G(M % A, A, (-hi) % A, (-lo) % A)
    if y < 0:
        return -1
    return -(-(lo + M * y) // A)


def first_hit(A, B, M, lo, hi):
    """Least x >= 0 with lo <= (A x + B) mod M <= hi, or -1 (Euclidean-type recursion)."""
    l, h = lo - B, hi - B
    if h - l + 1 >= M:
        return 0
    l %= M
    h %= M
    if l > h:
        return 0
    return _G(A % M, M, l, h)


def two_prime_fast(L, q, r):
    """Is 0 in S+-(qr, L) for odd L < q < r primes? O(log q) first-hit test."""
    l = (L - 1) // 2
    F = q * r - q - r
    beta = (F + L) // 2
    imin = max(0, (beta - (l + 1) * q) // r + 1)
    imax = min(l, beta // r)
    if imin > imax:
        return False
    x = first_hit(-r, beta - r * imin, q, 0, L)
    return 0 <= x <= imax - imin


def two_prime_points(L, q, r):
    """Odd lattice points (W, Y) in [1, L]^2 with |qr - qY - rW| <= L (direct search)."""
    out = []
    for W in range(1, L + 1, 2):
        for Y in range(1, L + 1, 2):
            if abs(q * r - q * Y - r * W) <= L:
                out.append((W, Y))
    return out


def two_prime_ij(L, q, r):
    """The (i, j) form: are there i, j in [0, l] with |2(qj + ri) - F| <= L? (linear scan over i)"""
    l = (L - 1) // 2
    F = q * r - q - r
    for i in range(l + 1):
        rest = F - 2 * r * i
        # need 2qj in [rest - L, rest + L]
        jlo = max(0, -(-(rest - L) // (2 * q)))
        jhi = min(l, (rest + L) // (2 * q))
        if jlo <= jhi:
            return True
    return False


def tail_solvable(T, L):
    """Is 0 in S+-(T, L) (odd L)? Returns (ok, how): split off large primes, then decide."""
    f = fac(T)
    changed = True
    while changed and f:
        changed = False
        for k in range(len(f) - 1, -1, -1):
            rest = 1
            for j, (p, e) in enumerate(f):
                if j != k:
                    rest *= p ** e
            if f[k][0] > L * sigma(rest):
                f = f[:k] + f[k + 1:]
                changed = True
                break
    if len(f) == 0:
        return False, 'split to 1'
    if len(f) == 1:
        return False, 'split to a prime power'
    if len(f) == 2 and f[0][1] == 1 and f[1][1] == 1 and L < f[0][0]:
        return two_prime_fast(L, f[0][0], f[1][0]), 'two primes'
    if len(f) == 3 and all(e == 1 for _, e in f) and L + 1 < f[0][0]:
        return three_prime(L, f[0][0], f[1][0], f[2][0]), 'three primes'
    T2 = 1
    for p, e in f:
        T2 *= p ** e
    s = sigma_f(f)
    if (L * s) % 2:
        return False, 'fallback'
    return bounded_sum(divisors_f(f), L, L * s // 2), 'fallback'


def decide(a, m):
    """Is 2^a m Zumkeller (m odd)? Returns (ok, how)."""
    N = 2 ** (a + 1) - 1
    if is_square(m):
        return False, 'odd sigma'
    K, T, L, _ = head_tail(m, N)
    if not is_square(K):
        return True, 'head'
    return tail_solvable(T, L)


def is_zum(n):
    a, m = odd_part(n)
    if a == 0:
        return zum_brute(n)
    return decide(a, m)[0]


def AZP(m):
    """A(m), Z(m), P(m) for odd non-square m: abundance, Zumkeller and practicality thresholds."""
    f = fac(m)
    s = sigma_f(f)
    A = 0
    while (2 ** (A + 1) - 1) * s < 2 ** (A + 1) * m:
        A += 1
    P = 0
    while head_tail(m, 2 ** (P + 1) - 1, f)[1] != 1:
        P += 1
    Z = A
    while Z < P and not decide(Z, m)[0]:
        Z += 1
    return A, Z, P


# ------------------------------------------------------------------ membership in S+-(pq, L), three-prime tails

def in_S_pq(t, p, q, L):
    """Is t = x + p y + q w + pq z with x, y, w, z in [0, L]? (L < p < q primes)"""
    if t < 0 or t > L * (1 + p) * (1 + q):
        return False
    zlo = max(0, -(-(t - L * (1 + p + q)) // (p * q)))
    zhi = min(L, t // (p * q))
    for z in range(zlo, zhi + 1):
        t1 = t - p * q * z
        # t1 - q w = x + p y with x = (t1 - q w) mod p <= L and 0 <= y <= L, i.e. 0 <= t1 - q w < (L + 1) p
        wlo = max(0, -(-(t1 - (L + 1) * p + 1) // q))
        whi = min(L, t1 // q)
        if wlo > whi:
            continue
        x = first_hit(-q, t1 - q * wlo, p, 0, L)
        if 0 <= x <= whi - wlo:
            return True
    return False


def in_Spm_pq(v, p, q, L):
    s = (1 + p) * (1 + q)
    if (v + L * s) % 2:
        return False
    return in_S_pq((v + L * s) // 2, p, q, L)


def three_prime(L, p, q, s):
    """0 in S+-(pqs, L) iff some B in [0, L sigma(pq) / s] has B and sB in S+-(pq, L)."""
    top = L * (1 + p) * (1 + q) // s
    for B in range(0, top + 1):
        if in_Spm_pq(B, p, q, L) and in_Spm_pq(s * B, p, q, L):
            return True
    return False


# ------------------------------------------------------------------ Table 1

def table1(a, PR=None):
    """Abundant 2^a qr with 2^(a+1) < q < r primes; returns (N, count, list of non-Zumkeller (q, r))."""
    N = 2 ** (a + 1) - 1
    cap = N * (N + 1)
    PR = PR or primes_up_to(N + cap + 2)
    ab, non = 0, []
    for qi, q in enumerate(PR):
        if q <= N + 1:
            continue
        if (q - N) * (q + 2 - N) > cap:
            break
        for r in PR[qi + 1:]:
            if (q - N) * (r - N) > cap:
                break
            ab += 1
            if not two_prime_fast(N, q, r):
                non.append((q, r))
    return N, ab, non


# ------------------------------------------------------------------ practical numbers, tau-sigma numbers

def practical_f(f):
    """Stewart-Sierpinski criterion: n = prod p_i^e_i (p increasing) is practical."""
    if not f or f[0][0] != 2:
        return not f   # 1 is practical, other odd numbers are not
    s = 1
    for p, e in f:
        if p > s + 1:
            return False
        s *= (p ** (e + 1) - 1) // (p - 1)
    return True


def is_practical(n):
    return practical_f(factor(n))


def tau_sigma_list(limit):
    return [(d, tau(d) * sigma(d)) for d in range(2, limit + 1) if (tau(d) * sigma(d)) % d == 0]


def sigma_tau_sieve(n):
    """sigma(k) and tau(k) for all k <= n, by a linear sieve."""
    sg = [0] * (n + 1)
    tu = [0] * (n + 1)
    pw = [0] * (n + 1)   # largest power of the least prime of k dividing k
    ex = [0] * (n + 1)
    sg[1] = tu[1] = 1
    primes = []
    comp = bytearray(n + 1)
    for i in range(2, n + 1):
        if not comp[i]:
            primes.append(i)
            sg[i], tu[i], pw[i], ex[i] = i + 1, 2, i, 1
        for p in primes:
            ip = i * p
            if ip > n:
                break
            comp[ip] = 1
            if i % p == 0:
                pw[ip] = pw[i] * p
                ex[ip] = ex[i] + 1
                rest = ip // pw[ip]
                sg[ip] = sg[rest] * ((pw[ip] * p - 1) // (p - 1))
                tu[ip] = tu[rest] * (ex[ip] + 1)
                break
            pw[ip], ex[ip] = p, 1
            sg[ip] = sg[i] * (p + 1)
            tu[ip] = tu[i] * 2
    return sg, tu


# ------------------------------------------------------------------ Fibonacci numbers

def fib(n):
    """F_n by fast doubling."""
    def fd(k):
        if k == 0:
            return 0, 1
        a, b = fd(k >> 1)
        c = a * (2 * b - a)
        d = a * a + b * b
        return (d, c + d) if k & 1 else (c, d)
    return fd(n)[0]


def vq(x, q):
    e = 0
    while x % q == 0:
        x //= q
        e += 1
    return e, x


E_SET = [7, 11, 13, 17, 19, 23, 29, 37, 41, 43, 47, 53, 59, 67, 71, 79, 89, 97, 103, 127, 131, 139, 157,
         179, 199, 229, 239, 307]
ABSORBED = [7, 11, 13, 17, 19, 23, 29, 37, 41, 43, 53, 59, 67, 71, 79, 89, 97, 139, 157, 179, 199]
TWO_PRIME_UNITARY = [(47, 563, 1129), (103, 617, 619), (127, 509, 1523), (131, 523, 1049), (229, 457, 1373),
                     (239, 479, 1433)]


def fib12p_status(p, small_primes, bound=2 * 10 ** 6):
    """For F_{12p} = 2^4 3^2 T: (shape ok, least prime of T if <= 404 with exponent 1 or None,
    upper bound for sigma(T)/T is < 404/403?, has a prime <= 404).

    The primes of T are = +-1 mod 2p; all of them below `bound` are found exactly, and the cofactor C
    (all primes > bound) contributes at most (1 + 1/(bound - 1))^k with k <= log C / log bound.
    """
    F = fib(12 * p)
    e2, F1 = vq(F, 2)
    e3, T = vq(F1, 3)
    shape = (e2 == 4 and e3 == 2)
    C = T
    logratio = 0.0
    first_power_small = None
    small = False
    for q in small_primes:
        if q > bound:
            break
        if q % (2 * p) not in (1, 2 * p - 1):
            continue
        if C % q:
            continue
        e, C = vq(C, q)
        if q <= 404:
            small = True
            if e == 1 and first_power_small is None:
                first_power_small = q
        # sigma(q^e)/q^e < q/(q-1)
        logratio += math.log((q ** (e + 1) - 1) / (q - 1)) - e * math.log(q)
    if C > 1:
        k = (C.bit_length()) / math.log2(bound) + 1
        logratio += k * math.log1p(1.0 / (bound - 1))
    return shape, first_power_small, logratio < math.log(404 / 403), small


# ------------------------------------------------------------------ the checks

def run(quick):
    global SIEVE
    SIEVE = Sieve(600000)

    section('The signed binary criterion and the decision procedure against brute force')
    top = 4000 if quick else 12000
    bad = [n for n in range(2, top + 1, 2) if is_zum(n) != zum_brute(n)]
    check('decision procedure (head, tail, splitting, two-prime and three-prime tests, knapsack) = brute force, '
          'every even n <= %d' % top, not bad, '%d differ %s' % (len(bad), bad[:5]))
    a_top, m_top = (3, 2000) if quick else (5, 8000)
    bad, nofall, total = [], 0, 0
    for a in range(1, a_top + 1):
        for m in range(1, m_top, 2):
            ok, how = decide(a, m)
            total += 1
            if how != 'fallback':
                nofall += 1
            if ok != zum_brute(2 ** a * m):
                bad.append((a, m))
    check('decision procedure = brute force for all odd m < %d and 1 <= a <= %d' % (m_top, a_top), not bad,
          '%d cases, %d without the knapsack fallback, %d differ %s' % (total, nofall, len(bad), bad[:5]))
    if not quick:
        print('INFO  cases decided without the knapsack fallback: %d of %d (the stated count is 19,801)'
              % (nofall, total))
    # signed criterion directly: 0 in S+-(m, N) by knapsack, against brute force
    bad = []
    for n in range(2, (1500 if quick else 4000) + 1, 2):
        a, m = odd_part(n)
        if signed_zero_brute(m, 2 ** (a + 1) - 1) != zum_brute(n):
            bad.append(n)
    check('signed binary criterion: 0 = sum s_d d (odd |s_d| <= N) iff Zumkeller, by two separate brute forces',
          not bad, str(bad[:5]))
    plus, minus = split_from_signs(2, 3, {1: -3, 3: 1})
    check('n = 12: s_1 = -3, s_3 = 1 give the halves {2, 12} and {1, 3, 4, 6}', plus == [2, 12] and minus == [1, 3, 4, 6],
          '%s | %s' % (plus, minus))
    bad = []
    for a in range(0, 7):
        N = 2 ** (a + 1) - 1
        for s in range(-N, N + 1, 2):
            if sum(e * 2 ** i for i, e in enumerate(expand(s, a))) != s:
                bad.append((a, s))
    check('every odd s with |s| <= 2^(a+1) - 1 has the signed binary expansion, a <= 6', not bad)
    # a partition found by brute force gives odd s_d with sum s_d d = 0, and the signs give the partition back
    okall, count = True, 0
    for n in range(2, 3001, 2):
        half = half_brute(n)
        if half is None:
            continue
        count += 1
        a, m = odd_part(n)
        N = 2 ** (a + 1) - 1
        c = {d: 0 for d in divisors(m)}
        for x in half:
            i, d = odd_part(x)
            c[d] += 2 ** i
        sd = {d: 2 * c[d] - N for d in c}
        p_, m_ = split_from_signs(a, m, sd)
        okall = okall and sum(sd[d] * d for d in sd) == 0 and p_ == half and sorted(p_ + m_) == divisors(n)
    check('subsets of divisors <-> coefficients c_d in [0, N]: every partition (even n <= 3000) gives odd s_d with '
          'sum s_d d = 0, and the signed binary digits give the same partition back', okall, '%d Zumkeller numbers' % count)

    section('Two-prime tails: the O(log q) first-hit test against the lattice points')
    Lmax, Pmax = (31, 200) if quick else (89, 400)
    PR = primes_up_to(Pmax)
    cases, bad = 0, []
    for L in range(1, Lmax + 1, 2):
        for qi, q in enumerate(PR):
            if q <= L:
                continue
            for r in PR[qi + 1:]:
                cases += 1
                if two_prime_fast(L, q, r) != two_prime_ij(L, q, r):
                    bad.append((L, q, r))
    check('first-hit test = (i, j) search for odd L <= %d, primes L < q < r < %d' % (Lmax, Pmax), not bad,
          '%d cases, %d differ' % (cases, len(bad)))
    if not quick:
        allL = sum(1 for L in range(1, 90) for qi, q in enumerate(PR) if q > max(L, 2) for r in PR[qi + 1:])
        print('INFO  %d triples with odd L; counting every L in 1..89 (odd primes q, r) gives %d triples, the '
              'stated case count is 184,289. The test is stated for odd L only, so only odd L are compared.'
              % (cases, allL))
        PR2 = primes_up_to(200)
        bad = []
        for L in range(1, 32, 2):
            for qi, q in enumerate(PR2):
                if q <= L:
                    continue
                for r in PR2[qi + 1:]:
                    if two_prime_fast(L, q, r) != signed_zero_brute(q * r, L):
                        bad.append((L, q, r))
        check('first-hit test = bounded knapsack on the divisors of qr, odd L <= 31, primes < 200', not bad, str(bad[:5]))
    bad = []
    for L in range(1, 16, 2):
        for qi, q in enumerate(PR[:30]):
            if q <= L:
                continue
            for r in PR[qi + 1:30]:
                pts = len(two_prime_points(L, q, r)) > 0
                if pts != two_prime_ij(L, q, r) or pts != signed_zero_brute(q * r, L):
                    bad.append((L, q, r))
    check('lattice points (W, Y) = (i, j) form = knapsack on the divisors of qr, odd L <= 15, primes < 120',
          not bad, str(bad[:5]))

    section('Table 1: abundant 2^a qr with 2^(a+1) < q < r, and the non-Zumkeller ones')
    T1 = [(1, 3, 1, 0, []), (2, 7, 3, 1, [(11, 17)]), (3, 15, 44, 2, [(19, 67), (23, 41)]),
          (4, 31, 81, 7, [(37, 173), (43, 101), (43, 107)]), (5, 63, 471, 11, [(67, 971), (67, 1039), (71, 461)]),
          (6, 127, 1735, 33, [(131, 3079), (131, 3209), (131, 3733)]),
          (7, 255, 8839, 45, [(263, 7561), (263, 7759), (263, 8087)]),
          (8, 511, 18408, 93, [(521, 23029), (521, 23549), (521, 24071)])]
    PR1 = primes_up_to(511 + 511 * 512 + 2)
    for a, N, ab, non, first in T1:
        if quick and a > 6:
            continue
        N2, ab2, non2 = table1(a, PR1)
        check('a = %d: N = %d, %d abundant, %d non-Zumkeller, first %s' % (a, N, ab, non, first or '--'),
              (N2, ab2, len(non2), non2[:3]) == (N, ab, non, first[:3]),
              'computed N = %d, %d, %d, %s' % (N2, ab2, len(non2), non2[:3]))
    bad = []
    for a in (2, 3):
        _, _, non = table1(a, PR1)
        for q, r in non:
            n = 2 ** a * q * r
            if zum_brute(n) or not abundant(n) or sigma(n) % 2:
                bad.append(n)
    check('the non-Zumkeller entries for a = 2, 3 are abundant, have even sigma and fail brute force', not bad, str(bad))
    bad = []
    for a in (1, 2, 3):
        for q in [p for p in PR if 2 < p < 2 ** (a + 1)]:
            for r in [p for p in PR if q < p < 60]:
                if not zum_brute(2 ** a * q * r):
                    bad.append((a, q, r))
    check('2^a qr with q < 2^(a+1) is Zumkeller (a <= 3, r < 60, brute force)', not bad, str(bad[:5]))
    check('748 = 2^2 * 11 * 17 is abundant with even sigma and not Zumkeller',
          abundant(748) and sigma(748) % 2 == 0 and not zum_brute(748))

    section('Thresholds A(m) <= Z(m) <= P(m) and Table 2')
    bad = []
    for m in range(3, 400, 2):
        if is_square(m):
            continue
        A, Z, P = AZP(m)
        z = 0
        while not zum_brute(2 ** z * m):
            z += 1
        if z != Z or not (A <= Z <= P) or any(zum_brute(2 ** b * m) != (b >= z) for b in range(z + 3)):
            bad.append(m)
    check('Z(m) by brute force, and 2^a m Zumkeller exactly for a >= Z(m), odd non-square m < 400', not bad, str(bad[:5]))
    bad = [m for m in range(1, 200, 2) if is_square(m) and any(zum_brute(2 ** a * m) for a in range(6))]
    check('odd square m: no 2^a m is Zumkeller (m < 200, a <= 5)', not bad)
    for m, want in ((187, (2, 3, 3)), (42813, (1, 2, 2)), (88173, (1, 2, 3))):
        check('A, Z, P of %d = %s' % (m, want), AZP(m) == want, str(AZP(m)))
    limit = 20000 if quick else 200000
    table, total, diffs, firsts, mid9qr = {}, 0, set(), {}, True
    for m in range(3, limit + 1, 2):
        if is_square(m):
            continue
        A, Z, P = AZP(m)
        total += 1
        f = fac(m)
        w = min(len(f), 4)
        c = 'Z=A=P' if Z == A == P else 'Z=A<P' if Z == A else 'A<Z=P' if Z == P else 'A<Z<P'
        table.setdefault(c, [0, 0, 0, 0])[w - 1] += 1
        diffs.add(Z - A)
        if Z > A and 'gt' not in firsts:
            firsts['gt'] = m
        if Z > A and w == 3 and 'gt3' not in firsts:
            firsts['gt3'] = m
        if c == 'A<Z<P':
            firsts.setdefault('mid', m)
            if not (len(f) == 3 and f[0] == (3, 2) and f[1][1] == 1 and f[2][1] == 1):
                mid9qr = False
    if quick:
        want = {'Z=A=P': [2274, 1426, 1223, 230], 'Z=A<P': [0, 2955, 1336, 60], 'A<Z=P': [0, 425, 0, 0]}
        check('odd non-square m <= 20000 by omega(m) (recount, same as the game)', table == want, str(table))
    else:
        want = {'Z=A=P': [18006, 10619, 10204, 5181], 'Z=A<P': [0, 28025, 20565, 2305],
                'A<Z=P': [0, 4263, 470, 0], 'A<Z<P': [0, 0, 138, 0]}
        for c in ('Z=A=P', 'Z=A<P', 'A<Z=P', 'A<Z<P'):
            check('Table 2 row %s: %s' % (c, want[c]), table.get(c) == want[c], 'computed %s' % table.get(c))
        check('Table 2: 99,776 odd non-square m <= 200000', total == 99776, str(total))
        check('Table 2: Z - A takes every value 0..9', sorted(diffs) == list(range(10)), str(sorted(diffs)))
        check('Table 2: first Z > A is 187, first with omega = 3 is 42813, first A < Z < P is 88173',
              (firsts.get('gt'), firsts.get('gt3'), firsts.get('mid')) == (187, 42813, 88173), str(firsts))
        check('Table 2: all A < Z < P cases are 3^2 q r', mid9qr)
        check('Z = A for 95.1% of the m', round(100 * (44010 + 50895) / total, 1) == 95.1)
        how = {}
        for m in range(3, limit + 1, 2):
            if not is_square(m):
                h = decide(max(1, AZP(m)[0]), m)[1]
                h = 'split' if h.startswith('split') else h
                how[h] = how.get(h, 0) + 1
        pct = {h: round(100 * v / total, 2) for h, v in how.items()}
        check('at a = max(1, A(m)): head 85.76%, split to 1 or a prime power 4.22%, two primes 4.69%, three primes '
              '2.62%, knapsack 2.70%', pct == {'head': 85.76, 'split': 4.22, 'two primes': 4.69, 'three primes': 2.62,
                                               'fallback': 2.7}, str(pct))

    section('Consequences: 2^a p^b, 9q, families of non-Zumkeller numbers')
    bad = []
    for a in range(1, 5):
        for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
            for b in range(1, 4):
                n = 2 ** a * p ** b
                if n <= 300000 and zum_brute(n) != (p < 2 ** (a + 1) and b % 2 == 1):
                    bad.append(n)
    check('2^a p^b is Zumkeller iff p < 2^(a+1) and b odd (a <= 4, brute force)', not bad, str(bad))
    bad = []
    for q in [5, 7, 11, 13, 17, 101, 1009] + ([3001, 6007] if not quick else []):
        A, Z, P = AZP(9 * q)
        z = 1
        while q > 13 * (2 ** (z + 1) - 1):
            z += 1
        if A != 1 or Z != z:
            bad.append(q)
    check('A(9q) = 1 and Z(9q) = min{a >= 1 : q <= 13(2^(a+1) - 1)}', not bad, str(bad))
    bad = []
    for a in (1, 2, 3):
        for q in [p for p in primes_up_to(13 * (2 ** (a + 2) - 1) + 60) if p > 3]:
            if zum_brute(2 ** a * 9 * q) != (q <= 13 * (2 ** (a + 1) - 1)):
                bad.append((a, q))
    check('2^a 9q is Zumkeller iff q <= 13(2^(a+1) - 1), a <= 3 (brute force)', not bad, str(bad[:5]))
    n = 4 * 187 * 1523
    check('2^2 * 11 * 17 * 1523 is not Zumkeller (decision and brute force)', not is_zum(n) and not zum_brute(n))
    rs = [r for r in primes_up_to(6000 if not quick else 2500) if r > 1512]
    bad = [r for r in rs if is_zum(4 * 187 * r)]
    check('2^2 * 11 * 17 * r is not Zumkeller for every prime 1512 < r < %d' % rs[-1], not bad, str(bad[:5]))
    # the family 2^a p^2 r_1 ... r_k
    a, p = 1, 3
    N = 2 ** (a + 1) - 1
    base = N * sigma(p * p)
    r1 = next(r for r in range(base + 1, 10 ** 6) if is_prime(r))
    r2 = next(r for r in range(base * (r1 + 1) + 1, 10 ** 7) if is_prime(r))
    ok = True
    for n in (2 * 9 * r1, 2 * 9 * r1 * r2):
        ok = ok and abundant(n) and sigma(n) % 2 == 0 and not zum_brute(n) and not is_zum(n)
    check('2 * 3^2 * %d and 2 * 3^2 * %d * %d: abundant, even sigma, not Zumkeller (brute force)' % (r1, r1, r2), ok)

    section('The divisibility condition d | tau(d) sigma(d)')
    ts = tau_sigma_list(240)[:10]
    check('first d: 2, 6, 12, 18, 24, 28, 40, 84, 120, 224 with k = 6, ..., 6048',
          [d for d, _ in ts] == [2, 6, 12, 18, 24, 28, 40, 84, 120, 224]
          and [k for _, k in ts] == [6, 48, 168, 234, 480, 336, 720, 2688, 5760, 6048], str(ts))
    d = 36498924
    k = tau(d) * sigma(d)
    check('d = 36,498,924 = 2^2 3^4 7^2 11^2 19: tau = 270, sigma = 128,422,140, k = 950 d = 2 * 131670^2',
          d == 4 * 81 * 49 * 121 * 19 and tau(d) == 270 and sigma(d) == 128422140 and k == 34673977800
          and k == 950 * d and k == 2 * 131670 ** 2 and sigma(k) % 2 == 1)
    lim = 10 ** 5 if quick else 10 ** 6
    sg, tu = sigma_tau_sieve(lim)
    sols = [d for d in range(2, lim + 1) if (sg[d] * tu[d]) % d == 0]
    allprac = all(d % 2 == 0 and is_practical(d) for d in sols)
    kprac = all(is_practical(sg[d] * tu[d]) for d in sols)
    kzum = all((not is_square(sg[d] * tu[d]) and not (sg[d] * tu[d] % 2 == 0 and is_square(sg[d] * tu[d] // 2)))
               for d in sols)
    check('every d <= %d with d | tau(d) sigma(d) is even and practical, and every k is practical' % lim,
          allprac and kprac, '%d solutions' % len(sols))
    check('... and no k there is a square or twice a square (so all are Zumkeller)', kzum)
    small_k = [sg[d] * tu[d] for d in sols if sg[d] * tu[d] <= 3000]
    check('... the k <= 3000 among them are Zumkeller by brute force', all(zum_brute(x) for x in small_k), str(small_k))
    odd_ts = [u for u in range(3, lim + 1, 2) if (sg[u] * tu[u]) % u == 0]
    check('no odd U, 1 < U <= %d, with U | tau(U) sigma(U)' % lim, not odd_ts, str(odd_ts[:5]))

    section('Abundant Fibonacci numbers F_{12p}')
    F372 = fib(372)
    want = 16 * 9 * 557 * 2417 * 63799 * 3010349 * 15917507 * 35510749 * 3020733700601 * 4531100550901 * 859886421593527043
    check('F_372 = 2^4 3^2 557 2417 63799 3010349 15917507 35510749 3020733700601 4531100550901 859886421593527043 '
          '(all prime)', F372 == want and len(str(F372)) == 78 and all(is_prime(x) for x in (
              557, 2417, 63799, 3010349, 15917507, 35510749, 3020733700601, 4531100550901, 859886421593527043)))
    check('F_372 is abundant and its sigma is even', 2 * F372 <= sigma_f([(2, 4), (3, 2)] + [(x, 1) for x in (
        557, 2417, 63799, 3010349, 15917507, 35510749, 3020733700601, 4531100550901, 859886421593527043)])
        and sigma_f([(x, 1) for x in (557, 2417)]) % 2 == 0)
    bad = []
    for p, q, r in TWO_PRIME_UNITARY:
        F = fib(12 * p)
        if F % (144 * q * r) or (F // q) % q == 0 or (F // r) % r == 0 or (F // 144) % 6 == 0:
            bad.append(p)
        if not two_prime_fast(403, q, r):
            bad.append(p)
    check('p = 47, 103, 127, 131, 229, 239: 144 q r is a unitary divisor of F_{12p} and 0 in S+-(qr, 403)', not bad, str(bad))
    F = fib(12 * 307)
    q3 = (613, 1229, 7369)
    uni = F % (144 * 613 * 1229 * 7369) == 0 and all((F // x) % x for x in q3) and (F // 144) % 6
    check('p = 307: 144 * 613 * 1229 * 7369 is a unitary divisor of F_3684 and 0 in S+-(613 * 1229 * 7369, 403)',
          uni and three_prime(403, *q3))
    lhs = lambda p: (1 + math.log(12 * p)) / (p - 2)
    first = next(p for p in range(3, 10 ** 5) if lhs(p) < math.log(404 / 403))
    check('large p: (1 + log 12p)/(p - 2) < log(404/403) for every p >= 4831 (it decreases in p), and 2p - 1 > 404',
          first == 4831 and all(lhs(p) > lhs(p + 1) for p in range(4831, 20000)), 'first p: %d' % first)
    print('INFO  the inequality starts at p = 4831, not at p = 4818; this does not matter for F_{12p}, because every '
          'prime p <= 5000 is treated by the direct computation below')
    pmax = 300 if quick else 5000
    PS = primes_up_to(2 * 10 ** 6)
    bad, E_found = [], []
    for p in [x for x in PS if 7 <= x <= pmax]:
        shape, fp, below, small = fib12p_status(p, PS)
        if not shape:
            bad.append(('shape', p))
        if fp is not None:
            E_found.append(p)
            continue
        if p in E_SET:
            E_found.append(p)
            continue
        if not below or small:
            bad.append(('bound', p))
    check('7 <= p <= %d: F_{12p} = 2^4 3^2 T with gcd(T, 6) = 1' % pmax, not [b for b in bad if b[0] == 'shape'])
    absorbed = [p for p in E_found if p not in [x for x, _, _ in TWO_PRIME_UNITARY] and p != 307]
    check('T has a prime factor <= 404 to the first power exactly for the 21 primes 7..29, 37, ..., 199',
          absorbed == [x for x in ABSORBED if x <= pmax], str(absorbed))
    check('for every other prime p <= %d outside E, sigma(T)/T < 404/403 (exact primes below 2*10^6, '
          'cofactor bounded), so F_{12p} is not Zumkeller' % pmax, not bad, str(bad[:5]))
    nonE = [p for p in PS if 31 <= p <= 293 and p not in E_SET]
    check('there are 32 primes 31 <= p <= 293 outside E', len(nonE) == 32, str(len(nonE)))
    print('INFO  not rerun here: the 572 abundant Fibonacci numbers F_n with n <= 3700, the count of 149 solutions '
          'of d | tau(d) sigma(d) up to 10^8, the search for odd U below 10^10, and the 1,411 random three-prime cases')


def main():
    quick = '--quick' in sys.argv
    run(quick)
    el = time.time() - T0
    print('\n%d checks, %d passed, %d failed, %.0f s' % (len(RESULTS), sum(RESULTS), len(RESULTS) - sum(RESULTS), el))
    return 0 if all(RESULTS) else 1


if __name__ == '__main__':
    sys.exit(main())
