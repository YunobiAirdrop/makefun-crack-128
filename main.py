import gc
import os
from math import gcd, isqrt

# Primes below 1000 and their product (primorial), for batch small-factor
# stripping with a single gcd per number.
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
          61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131,
          137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197,
          199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271,
          277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353,
          359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433,
          439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
          521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
          607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677,
          683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769,
          773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859,
          863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953,
          967, 971, 977, 983, 991, 997)
PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696

PACK = 6  # moduli packed into one CRT big-int iteration


def is_prime(n):
    # Deterministic Miller-Rabin. n is odd, >= 10^6, no prime factor < 1000.
    # Tiered base sets are proven for their ranges; the 7-base set is proven
    # for every n < 2^64.
    if n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = ((d & -d).bit_length() - 1)
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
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


def main():
    gc.disable()
    ind = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    outd = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    name = os.listdir(ind)[0]
    with open(os.path.join(ind, name), 'rb') as f:
        data = f.read()
    nums = list(map(int, data.split()))
    xs = nums[1:1 + nums[0]]

    results = {}
    queue = []  # (m, x): composite cofactor m of x, awaiting rho

    def classify(x, m):
        # m has no prime factor < 1000.
        while True:
            if m == 1:
                return
            if m < 1000000:
                results[x].append(m)
                return
            r = isqrt(m)
            if r * r == m:
                classify(x, r)
                classify(x, r)
                return
            if is_prime(m):
                results[x].append(m)
                return
            t = round(m ** (1.0 / 3.0))
            while t * t * t > m:
                t -= 1
            while (t + 1) * (t + 1) * (t + 1) <= m:
                t += 1
            if t * t * t == m:
                classify(x, t)
                classify(x, t)
                classify(x, t)
                return
            queue.append((m, x))
            return

    def solo_rho(x, n, c):
        # Pollard-Brent for one modulus; used only on rare packed failures.
        while True:
            y = 2
            q = 1
            r = 1
            g = 1
            while g == 1:
                xanch = y
                for _ in range(r):
                    y = (y * y + c) % n
                k = 0
                while k < r and g == 1:
                    ys = y
                    batch = r - k
                    if batch > 64:
                        batch = 64
                    for _ in range(batch):
                        y = (y * y + c) % n
                        q = q * (xanch - y) % n
                    g = gcd(q, n)
                    k += batch
                r <<= 1
                if r > 1 << 22:
                    break
            if g == n:
                # Backtrack the last batch step by step.
                g = 1
                while g == 1:
                    ys = (ys * ys + c) % n
                    g = gcd(xanch - ys, n)
            if 1 < g < n:
                classify(x, g)
                classify(x, n // g)
                return
            c += 2  # unlucky polynomial: retry with the next one

    # Phase 1: strip small factors, classify the remainder of each number.
    for x in dict.fromkeys(xs):
        m = x
        fac = []
        g = gcd(m, PRIMORIAL)
        if g > 1:
            for p in PRIMES:
                if p * p > g:
                    break
                if g % p == 0:
                    while m % p == 0:
                        m //= p
                        fac.append(p)
                    g //= p
                    if g == 1:
                        break
            if g > 1:
                while m % g == 0:
                    m //= g
                    fac.append(g)
        results[x] = fac
        classify(x, m)

    # Phase 2: CRT-packed Pollard-Brent. PACK moduli share one big-int
    # iteration y -> y^2 + 1 (mod M), M = product of the lane moduli; each
    # lane sees its own iteration modulo its own n. A pack runs to
    # completion without refilling: refilling would reset the Brent block
    # size r that the surviving hard lanes have built up, which measured
    # far slower than the packing gain. Sub-cofactors queue for later packs.
    queue.sort()
    lanes = []  # list of (m, x)
    M = 1
    y = 2
    q = 1
    r = 1
    fresh = True
    while queue or lanes:
        while fresh and len(lanes) < PACK and queue:
            m, x = queue.pop()
            if lanes:
                g = gcd(M, m)
                if 1 < g < m:
                    classify(x, g)
                    classify(x, m // g)
                    continue
                M *= m
            else:
                M = m
                y = 2
                q = 1
                r = 1
            lanes.append((m, x))
        if not lanes:
            fresh = True
            continue
        fresh = False
        xanch = y
        for _ in range(r // 4):
            y = (y * y + 1) % M
            y = (y * y + 1) % M
            y = (y * y + 1) % M
            y = (y * y + 1) % M
        for _ in range(r & 3):
            y = (y * y + 1) % M
        k = 0
        g = 1
        ys = y
        batch = 0
        step = 16 if r < 256 else 64 if r < 8192 else 128
        while k < r:
            ys = y
            batch = r - k
            if batch > step:
                batch = step
            for _ in range(batch // 4):
                y = (y * y + 1) % M
                q = q * (xanch - y) % M
                y = (y * y + 1) % M
                q = q * (xanch - y) % M
                y = (y * y + 1) % M
                q = q * (xanch - y) % M
                y = (y * y + 1) % M
                q = q * (xanch - y) % M
            for _ in range(batch & 3):
                y = (y * y + 1) % M
                q = q * (xanch - y) % M
            k += batch
            g = gcd(q, M)
            if g > 1:
                break
        if g == 1:
            r <<= 1
            if r > 1 << 21:
                # Stall safeguard: finish lanes solo with other polynomials.
                for m, x in lanes:
                    solo_rho(x, m, 3)
                lanes = []
            continue
        newlanes = []
        for m, x in lanes:
            gi = gcd(q, m)
            if gi == 1:
                newlanes.append((m, x))
            elif gi < m:
                classify(x, gi)
                classify(x, m // gi)
            else:
                # Both factors collided inside one batch: backtrack this
                # lane through the batch step by step.
                xa = xanch % m
                yy = ys % m
                d = 1
                for _ in range(batch):
                    yy = (yy * yy + 1) % m
                    d = gcd(xa - yy, m)
                    if d > 1:
                        break
                if 1 < d < m:
                    classify(x, d)
                    classify(x, m // d)
                else:
                    solo_rho(x, m, 3)
        lanes = newlanes
        q = 1
        if lanes:
            M = 1
            for m, _x in lanes:
                M *= m
            y %= M
        else:
            r = 1
            fresh = True

    out = '\n'.join(' '.join(map(str, sorted(results[x]))) for x in xs)
    outname = name.rsplit('.', 1)[0] + '.out'
    with open(os.path.join(outd, outname), 'wb') as f:
        f.write(out.encode())
        f.write(b'\n')
    os._exit(0)


main()
