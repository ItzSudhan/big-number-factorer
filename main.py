"""Prime factors of up to 128 integers below 2^62.

Trial division by the primes below 1000 (skipped when one gcd shows there is
nothing to find), a deterministic Miller-Rabin test, a square check, and
Pollard's rho with Brent's cycle search for what is left.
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


TRIAL = small_primes(1000)[1:]          # odd primes below 1000
TRIAL_PRODUCT = 1
for _p in TRIAL:
    TRIAL_PRODUCT *= _p
TRIAL_LIMIT_SQ = 1000 * 1000

# Miller-Rabin bases. (2, 7, 61) decides every n < 4,759,123,141 (Jaeschke);
# Sinclair's seven bases decide every n < 2^64. Every n tested here has no
# prime factor below 1000 and is at least 10^6, and above 4,759,123,141 every
# base is smaller than n, so no base is ever 0 mod n.
BASES_SMALL = (2, 7, 61)
BASES_LARGE = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic for n < 2^64 with no prime factor below 1000."""
    if n < TRIAL_LIMIT_SQ:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    m = n - 1
    for a in (BASES_SMALL if n < 4759123141 else BASES_LARGE):
        x = pow(a, d, n)
        if x == 1 or x == m:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == m:
                break
        else:
            return False
    return True


def rho(n):
    """A non-trivial factor of the composite n (Pollard-Brent, batched gcd).

    The sequence is y -> y*y + c mod n. Each round saves x, walks r steps,
    then walks r more multiplying the differences x - y into q, taking a gcd
    with n every 128 steps. Two steps share one reduction of q.
    """
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim >> 1):
                    y1 = (y * y + c) % n
                    y = (y1 * y1 + c) % n
                    q = q * (x - y1) * (x - y) % n
                if lim & 1:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += lim
            r <<= 1
        if g == n:
            # the batch overshot: walk it again one step at a time
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor_large(n, out):
    """Append the prime factors of n (no prime factor below 1000) to out."""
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
    if not x & 1:
        tz = (x & -x).bit_length() - 1
        out = [2] * tz
        x >>= tz
    if x == 1:
        return out
    g = gcd(x, TRIAL_PRODUCT)
    if g != 1:
        for p in TRIAL:
            if g % p == 0:
                x //= p
                out.append(p)
                while x % p == 0:
                    x //= p
                    out.append(p)
                g //= p
                if g == 1:
                    break
        if x == 1:
            return out
    big = []
    factor_large(x, big)
    if len(big) > 1:
        big.sort()
    out.extend(big)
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
