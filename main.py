"""Divisor Sum Sprint: exact sigma(X) for up to 128 integers below 2^62.

Pipeline per distinct input: strip small prime factors with a few gcds
against primorial blocks, shortcut perfect squares/cubes, test the
remainder for primality (deterministic Miller-Rabin below 4.76e9,
Baillie-PSW above it, which has no counterexamples below 2^64), and split
remaining composites with Pollard-Brent rho.  Rho runs are CRT-packed:
up to five numbers share one Brent walk modulo their product, so each
Python-level step advances every lane at once; finished lanes are dropped
by reducing the packed state modulo the product of the rest.
"""

from math import gcd, isqrt, prod
from os import environ, listdir

# Primorial blocks covering the odd primes up to 251.  One gcd per block
# tells whether any of its primes divide the number.
_BLOCK_PRIMES = (
    (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47),
    (53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127),
    (131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
     197, 199, 211, 223, 227, 229, 233, 239, 241, 251),
)
BLOCKS = tuple((primes, prod(primes)) for primes in _BLOCK_PRIMES)


def jacobi(a, n):
    """Jacobi symbol (a/n) for odd positive n and small a."""
    t = 1
    if a < 0:
        a = -a
        if n & 3 == 3:
            t = -t
    while a and a & 1 == 0:
        a >>= 1
        if n & 7 in (3, 5):
            t = -t
    while a > 1:
        if a & 3 == 3 and n & 3 == 3:
            t = -t
        a, n = n % a, a
        if a == 0:
            return 0
        while a & 1 == 0:
            a >>= 1
            if n & 7 in (3, 5):
                t = -t
    return t


def strong_lucas(n):
    """Strong Lucas test with Selfridge parameters (P = 1)."""
    D = 5
    while True:
        j = jacobi(D, n)
        if j == -1:
            break
        if j == 0:
            return abs(D) == n
        D = -(D + 2) if D > 0 else -(D - 2)
    Q = (1 - D) // 4
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Walk the bits of d keeping the pair (V_k, V_{k+1}) and Qk = Q^k,
    # where V is the Lucas sequence for (P, Q) = (1, Q).
    Vk = 1
    Vk1 = (1 - 2 * Q) % n
    Qk = Q % n
    if Q == -1:
        # Q^k is just a sign here: -1 for odd k, +1 for even k.
        for bit in bin(d)[3:]:
            if bit == "0":
                Vk1 = (Vk * Vk1 - Qk) % n
                Vk = (Vk * Vk - 2 * Qk) % n
                Qk = 1
            else:
                Vk = (Vk * Vk1 - Qk) % n
                Vk1 = (Vk1 * Vk1 + 2 * Qk) % n
                Qk = -1
    else:
        for bit in bin(d)[3:]:
            if bit == "0":
                Vk1 = (Vk * Vk1 - Qk) % n
                Vk = (Vk * Vk - 2 * Qk) % n
                Qk = Qk * Qk % n
            else:
                Vk = (Vk * Vk1 - Qk) % n
                Vk1 = (Vk1 * Vk1 - 2 * Qk * Q) % n
                Qk = Qk * Qk * Q % n
    # U_d == 0 (mod n) iff 2*V_{d+1} == V_d (mod n), as D*U_d equals
    # 2*V_{d+1} - V_d and gcd(D, n) = 1.  Both values lie in [0, n).
    t = 2 * Vk1 - Vk
    if Vk == 0 or t == 0 or t == n:
        return True
    V = Vk
    for _ in range(s - 1):
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if V == 0:
            return True
    return False


def is_prime(n):
    """Deterministic primality for n < 2^62 (n odd, no factor <= 251)."""
    if n < 4759123141:
        # Bases 2, 7, 61 decide every n below 4,759,123,141.
        d = n - 1
        s = (d & -d).bit_length() - 1
        d >>= s
        for a in (2, 7, 61):
            if a % n == 0:
                continue
            x = pow(a, d, n)
            if x == 1 or x == n - 1:
                continue
            for _ in range(s - 1):
                x = x * x % n
                if x == n - 1:
                    break
            else:
                return False
        return True
    # Baillie-PSW: strong Miller-Rabin base 2, then strong Lucas.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return strong_lucas(n)


def rho_scalar(n, c=1):
    """One Pollard-Brent factor of composite n; retries constants."""
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            x = y
            q = 1
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                full = lim // 8
                for _ in range(full):
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim - full * 8):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g
        c += 1


def rho_batch(lanes, c=1):
    """One nontrivial factor of each composite in lanes.

    The lanes share a single Brent walk modulo N = product(lanes):
    reducing the packed state modulo a lane gives that lane's own walk,
    because every lane starts at 2 with the same polynomial x^2 + c.
    """
    if len(lanes) == 1:
        return [rho_scalar(lanes[0], c)]
    res = [0] * len(lanes)
    active = list(range(len(lanes)))
    traps = []
    N = prod(lanes)
    y = 2
    r = 1
    while active:
        x = y
        q = 1
        rr = r
        while rr >= 8:
            y = (y * y + c) % N
            y = (y * y + c) % N
            y = (y * y + c) % N
            y = (y * y + c) % N
            y = (y * y + c) % N
            y = (y * y + c) % N
            y = (y * y + c) % N
            y = (y * y + c) % N
            rr -= 8
        for _ in range(rr):
            y = (y * y + c) % N
        k = 0
        while k < r and active:
            ys = y
            lim = 256 if r - k > 256 else r - k
            ll = lim
            while ll >= 8:
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                ll -= 8
            for _ in range(ll):
                y = (y * y + c) % N
                q = q * (x - y) % N
            done = []
            for i in active:
                g = gcd(q, lanes[i])
                if g > 1:
                    done.append((i, g))
            for i, g in done:
                if g == lanes[i]:
                    # Both factors collided inside this batch (or the
                    # walk cycled modulo the lane): replay it alone.
                    ni = lanes[i]
                    xi = x % ni
                    ysi = ys % ni
                    while True:
                        ysi = (ysi * ysi + c) % ni
                        g = gcd(xi - ysi, ni)
                        if g > 1:
                            break
                    if g == ni:
                        traps.append(i)
                        active.remove(i)
                        continue
                res[i] = g
                active.remove(i)
            if done and active:
                N = prod(lanes[i] for i in active)
                y %= N
                x %= N
                q %= N
            k += 256
        r <<= 1
    if traps:
        # This constant cycles without a factor on those lanes; rerun
        # them packed together under the next constant.
        sub = rho_batch([lanes[i] for i in traps], c + 1)
        for i, g in zip(traps, sub):
            res[i] = g
    return res


def main():
    indir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outdir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(f for f in listdir(indir) if f.endswith(".in"))
    with open(indir + "/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()[1:]))

    index = {}
    facs = []
    items = []  # (owner index, value, exponent multiplier)
    for x in nums:
        if x in index:
            continue
        idx = len(facs)
        index[x] = idx
        n = x
        fac = {}
        v = (n & -n).bit_length() - 1
        if v:
            fac[2] = v
            n >>= v
        if n > 1:
            for primes, primorial in BLOCKS:
                if n == 1:
                    break
                g = gcd(n, primorial)
                if g > 1:
                    for p in primes:
                        if g % p == 0:
                            g //= p
                            e = 1
                            n //= p
                            while n % p == 0:
                                n //= p
                                e += 1
                            fac[p] = e
                            if g == 1:
                                break
        facs.append(fac)
        if n > 1:
            items.append((idx, n, 1))

    while items:
        nxt = []
        composites = []
        for idx, n, mult in items:
            root = isqrt(n)
            if root * root == n:
                nxt.append((idx, root, mult * 2))
                continue
            if n > 10 ** 15:
                r = round(n ** (1 / 3))
                while (r + 1) ** 3 <= n:
                    r += 1
                while r ** 3 > n:
                    r -= 1
                if r ** 3 == n:
                    nxt.append((idx, r, mult * 3))
                    continue
            if is_prime(n):
                fac = facs[idx]
                fac[n] = fac.get(n, 0) + mult
            else:
                composites.append((idx, n, mult))
        if composites:
            composites.sort(key=lambda t: t[1], reverse=True)
            groups = (len(composites) + 4) // 5
            base, extra = divmod(len(composites), groups)
            pos = 0
            for gi in range(groups):
                size = base + (1 if gi < extra else 0)
                group = composites[pos:pos + size]
                pos += size
                factors = rho_batch([t[1] for t in group])
                for (idx, n, mult), d in zip(group, factors):
                    nxt.append((idx, d, mult))
                    nxt.append((idx, n // d, mult))
        items = nxt

    sigmas = []
    for fac in facs:
        s = 1
        for p, e in fac.items():
            s *= (p ** (e + 1) - 1) // (p - 1)
        sigmas.append(s)
    out = "\n".join(str(sigmas[index[x]]) for x in nums) + "\n"
    with open(outdir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write(out)


if __name__ == "__main__":
    main()
