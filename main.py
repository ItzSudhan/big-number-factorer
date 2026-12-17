"""Prime factors of up to 128 integers below 2^62.

Trial division by the primes below 1000, a deterministic Miller-Rabin test,
and Pollard's rho with Brent's cycle search for what is left.
"""
import os
from math import gcd, isqrt


def small_primes(limit):
    sieve = bytearray([1]) * limit
    sieve[0] = sieve[1] = 0
    for i in range(2, isqrt(limit - 1) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytes(len(range(i * i, limit, i)))
    return [i for i in range(limit) if sieve[i]]


TRIAL = small_primes(1000)
TRIAL_LIMIT_SQ = 1000 * 1000


def is_prime(n):
    """Deterministic for n < 2^64 (n has no prime factor below 1000)."""
    if n < TRIAL_LIMIT_SQ:
        return True
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    if n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    elif n < 3825123056546413051:
        bases = (2, 3, 5, 7, 11, 13, 17, 19, 23)
    else:
        bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for a in bases:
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


def rho(n):
    """A non-trivial factor of the odd composite n (Pollard-Brent)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        m = 128
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor_large(n, out):
    """Append the prime factors of n (no factor below 1000) to out."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        factor_large(r, out)
        factor_large(r, out)
        return
    d = rho(n)
    factor_large(d, out)
    factor_large(n // d, out)


def factorize(x):
    out = []
    for p in TRIAL:
        if p * p > x:
            break
        if x % p == 0:
            x //= p
            out.append(p)
            while x % p == 0:
                x //= p
                out.append(p)
    else:
        if x > 1:
            big = []
            factor_large(x, big)
            big.sort()
            out.extend(big)
            return out
    if x > 1:
        out.append(x)
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    for name in os.listdir(in_dir):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as f:
            nums = f.read().split()
        count = int(nums[0])
        memo = {}
        lines = []
        for tok in nums[1:count + 1]:
            line = memo.get(tok)
            if line is None:
                line = " ".join(map(str, factorize(int(tok))))
                memo[tok] = line
            lines.append(line)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write("\n".join(lines) + "\n")


main()
