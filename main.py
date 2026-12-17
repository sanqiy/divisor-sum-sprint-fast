"""Sum of divisors for up to 128 integers below 2^62.

Strategy: strip tiny prime factors, prove primality with a deterministic
Miller-Rabin base set for 64-bit integers, and split stubborn composites
with Brent's variant of Pollard's rho (batched gcds). Sigma is then built
from the prime factorisation.
"""
import glob
import os
import sys
from math import gcd, isqrt

SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113,
)
# Deterministic for every n < 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def brent_split(n):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    attempt = 0
    while True:
        attempt += 1
        c = attempt * 2654435761 % (n - 1) + 1
        y = (attempt * 40503 + 12345) % n
        batch = 128
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(batch, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # unlucky polynomial; try the next one


def collect(n, bag):
    """Append the prime factors of n (with multiplicity) to bag."""
    if n == 1:
        return
    if is_prime(n):
        bag.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        collect(root, bag)
        collect(root, bag)
        return
    d = brent_split(n)
    collect(d, bag)
    collect(n // d, bag)


def sigma(x):
    factors = []
    rest = x
    for p in SMALL_PRIMES:
        if p * p > rest:
            break
        while rest % p == 0:
            factors.append(p)
            rest //= p
    if rest > 1:
        collect(rest, factors)
    factors.sort()
    total = 1
    i = 0
    while i < len(factors):
        p = factors[i]
        term = 1
        power = 1
        while i < len(factors) and factors[i] == p:
            power *= p
            term += power
            i += 1
        total *= term
    return total


def solve_text(text):
    numbers = [int(tok) for tok in text.split()]
    if not numbers:
        return ""
    count = numbers[0]
    cases = numbers[1:1 + count]
    seen = {}
    answers = []
    for x in cases:
        if x not in seen:
            seen[x] = sigma(x)
        answers.append(str(seen[x]))
    return "\n".join(answers) + "\n"


def main():
    inputs = sorted(glob.glob("/input/*.in"))
    if inputs:
        os.makedirs("/output", exist_ok=True)
        for path in inputs:
            stem = os.path.basename(path)[:-3]
            with open(path, "r", encoding="utf-8") as fh:
                answer = solve_text(fh.read())
            with open("/output/" + stem + ".out", "w", encoding="utf-8") as fh:
                fh.write(answer)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
