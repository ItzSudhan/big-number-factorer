"""Prime factors of up to 128 integers below 2^62.

Small primes are stripped with one gcd against their product, what is left is
tested with a deterministic Miller-Rabin and a square check, and every
composite left in the file is split by Pollard-Brent rho run on several of
them at once: the walk is taken modulo their product, so one big-number step
moves every one of them (by the Chinese remainder theorem it is the same walk
modulo each). All walks keep one Brent schedule, so packs that lose numbers
are merged again by the Chinese remainder theorem. Numbers that last a while
also get one try of Pollard's p-1 (both stages), a pack at a time.
"""
import os
from math import gcd, isqrt

PACK = 3        # numbers walked together
R0 = 32         # length of Brent's first round
BATCH = 128     # steps between gcds
B1 = 2000       # p-1 stage 1 bound
B2 = 30000      # p-1 stage 2 bound
PM1_ROUND = 1024  # p-1 runs after the rho round of this length


def small_primes(limit):
    sieve = bytearray([1]) * limit
    sieve[0] = sieve[1] = 0
    for i in range(2, isqrt(limit - 1) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytes(len(range(i * i, limit, i)))
    return [i for i in range(limit) if sieve[i]]


TRIAL = small_primes(1000)[1:]  # odd primes below 1000
TRIAL_PRODUCT = 1
for _p in TRIAL:
    TRIAL_PRODUCT *= _p

# Miller-Rabin bases. (2, 7, 61) decides every n < 4,759,123,141 (Jaeschke);
# Sinclair's seven bases decide every n < 2^64. Every n tested here has no
# prime factor below 1000 and is at least 10^6, and above 4,759,123,141 every
# base is smaller than n, so no base is ever 0 mod n.
BASES_SMALL = (2, 7, 61)
BASES_LARGE = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic for n < 2^64 with no prime factor below 1000."""
    if n < 1000000:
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


PM1 = []  # the p-1 tables, made the first time they are needed


def pm1_tables():
    from itertools import compress
    sieve = bytearray([1]) * (B2 + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, isqrt(B2) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytes(len(range(i * i, B2 + 1, i)))
    ps = list(compress(range(B2 + 1), sieve))
    e = 1
    i = 0
    while ps[i] <= B1:
        p = ps[i]
        pk = p
        while pk * p <= B1:
            pk *= p
        e *= pk
        i += 1
    tail = ps[i:]
    halves = [(b - a) >> 1 for a, b in zip(tail, tail[1:])]
    PM1.extend((e, tail[0], halves, max(halves)))


def pm1(M):
    """Pollard's p-1 on M (a product of numbers), base 2: stage 1 with every
    prime power up to B1, then stage 2 with each prime up to B2 alone.
    Returns the gcd of what it built with M (1 if nothing was found)."""
    if not PM1:
        pm1_tables()
    e, p0, halves, hmax = PM1
    a = pow(2, e, M)
    g = gcd(a - 1, M)
    if g != 1:
        return g
    a2 = a * a % M
    step = [1, a2]                      # step[h] = a^(2h)
    for _ in range(hmax - 1):
        step.append(step[-1] * a2 % M)
    aq = pow(a, p0, M)                  # a^q for each prime q in turn
    acc = aq - 1
    for h in halves:
        aq = aq * step[h] % M
        acc = acc * (aq - 1) % M
    return gcd(acc, M)


def merge(packs):
    """Merge packs [numbers, M, y, x] that have room, by the Chinese remainder
    theorem (their walks are in step)."""
    packs.sort(key=lambda p: len(p[0]))
    out = []
    for p in packs:
        a = out[-1] if out else None
        if a and len(a[0]) + len(p[0]) <= PACK and gcd(a[1], p[1]) == 1:
            m = p[1]
            t = pow(a[1] % m, -1, m)
            a[2] += a[1] * ((p[2] - a[2]) * t % m)
            a[3] += a[1] * ((p[3] - a[3]) * t % m)
            a[1] *= m
            a[0] = a[0] + p[0]
        else:
            out.append(p)
    return out


def drop(p, keep):
    """Keep only the numbers keep in pack p, its walk reduced to match."""
    M = 1
    for n in keep:
        M *= n
    p[0] = keep
    p[1] = M
    p[2] %= M
    p[3] %= M


def rho_run(comps, c, split, retry):
    """Split the composites in comps with Brent's rho, y -> y*y + c from 2.

    Each round saves x = y, walks r steps, then r more multiplying the
    differences x - y into q, with a gcd every BATCH steps; r doubles."""
    packs = []
    for i in range(0, len(comps), PACK):
        nums = comps[i:i + PACK]
        M = 1
        for n in nums:
            M *= n
        packs.append([nums, M, 2, 2])
    r = R0
    while packs:
        for p in packs:
            M = p[1]
            y = p[2]
            p[3] = y
            if len(p[0]) == 1:
                for _ in range(r >> 1):
                    y = (y * y + c) % M
                    y = (y * y + c) % M
            else:
                for _ in range(r):
                    y = (y * y + c) % M
            p[2] = y
        k = 0
        while k < r and packs:
            lim = r - k
            if lim > BATCH:
                lim = BATCH
            k += lim
            changed = False
            for p in packs:
                nums, M, y, x = p
                ys = y
                q = 1
                if len(nums) == 1:
                    for _ in range(lim >> 1):
                        y1 = (y * y + c) % M
                        y = (y1 * y1 + c) % M
                        q = q * (x - y1) * (x - y) % M
                else:
                    for _ in range(lim):
                        y = (y * y + c) % M
                        q = q * (x - y) % M
                p[2] = y
                g = gcd(q, M)
                if g == 1:
                    continue
                changed = True
                keep = []
                for n in nums:
                    d = gcd(g, n)
                    if d == 1:
                        keep.append(n)
                        continue
                    if d == n:
                        # every factor of n met in this batch: step it alone
                        xb = x % n
                        yb = ys % n
                        for _ in range(lim):
                            yb = (yb * yb + c) % n
                            d = gcd(xb - yb, n)
                            if d != 1:
                                break
                        if d == n or d == 1:
                            retry.append(n)
                            continue
                    split(n, d)
                drop(p, keep)
            if changed:
                packs = [p for p in packs if p[0]]
                if len(packs) > 1:
                    packs = merge(packs)
        if r == PM1_ROUND and c == 1:
            changed = False
            for p in packs:
                g = pm1(p[1])
                if g == 1:
                    continue
                keep = []
                for n in p[0]:
                    d = gcd(g, n)
                    if d == 1 or d == n:
                        keep.append(n)
                    else:
                        split(n, d)
                if len(keep) != len(p[0]):
                    changed = True
                    drop(p, keep)
            if changed:
                packs = [p for p in packs if p[0]]
                if len(packs) > 1:
                    packs = merge(packs)
        r <<= 1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    for name in os.listdir(in_dir):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as f:
            toks = f.read().split()
        count = int(toks[0])
        toks = toks[1:count + 1]
        small = {}      # token -> its prime factors below 1000
        rest = {}       # token -> what is left (1, a prime or a composite)
        parts = {}      # composite -> (a, b) with a * b equal to it
        seen = set()
        queue = []

        def add(m):
            # m has no prime factor below 1000; queue it if composite
            if m in seen:
                return
            seen.add(m)
            if is_prime(m):
                return
            s = isqrt(m)
            if s * s == m:
                parts[m] = (s, s)
                add(s)
                return
            queue.append(m)

        def split(n, d):
            parts[n] = (d, n // d)
            add(d)
            add(n // d)

        for tok in toks:
            if tok in small:
                continue
            x = int(tok)
            out = []
            if not x & 1:
                tz = (x & -x).bit_length() - 1
                out = [2] * tz
                x >>= tz
            if x > 1:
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
                if x > 1:
                    add(x)
            small[tok] = out
            rest[tok] = x
        c = 1
        while queue:
            comps = queue
            queue = []
            rho_run(comps, c, split, queue)
            c += 1

        lines = []
        memo = {}
        for tok in toks:
            line = memo.get(tok)
            if line is None:
                fs = small[tok]
                x = rest[tok]
                if x > 1:
                    big = []
                    stack = [x]
                    while stack:
                        n = stack.pop()
                        if n in parts:
                            stack.extend(parts[n])
                        else:
                            big.append(n)
                    big.sort()
                    fs = fs + big
                line = " ".join(map(str, fs))
                memo[tok] = line
            lines.append(line)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write("\n".join(lines) + "\n")


main()
