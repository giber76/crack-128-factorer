"""Fastest Python factorer for up to 128 integers below 2^62.

Pipeline per number:
  1. One gcd against the primorial of the primes below 1000 finds every
     small prime factor at once (C-speed), instead of 168 trial divisions.
  2. Deterministic Miller-Rabin: size-tiered base sets, ending with the
     seven bases proven for every n < 2^64.
  3. Pollard's rho with Brent's cycle search, batch gcd every 256 steps,
     the difference product accumulated eight at a time between reductions.
  4. Pollard p-1 stages interrupt a long rho walk: built-in pow does the
     exponentiation in C, so a B=2000 stage costs a fraction of a
     millisecond yet cracks any factor p whose p-1 is 2000-smooth.  The
     walk resumes afterwards, so a failed stage wastes only its own cost.
"""

import os
from math import gcd, isqrt, prod


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(limit) if sieve[i]]


_SMALL = _primes_below(1000)
_PRIMORIAL = prod(_SMALL)

# Pollard p-1 exponents: E(B) = prod p^floor(log_p B) over primes p <= B,
# stored as successive multipliers E(500), E(2000)/E(500), E(8000)/E(2000)
# so each stage continues where the previous one stopped.
_PM1 = tuple(
    int.from_bytes(bytes.fromhex(h), "big")
    for h in (
        "0d474c2d4b7330cfeb00f3a1574d81ab823102ec91693c48d9845eb359c0da8609477df49598d1d838c8bb315a5add55bb193f4f790e6ec892e4779986fefd0b8ce5273a38952ee050f1dc5dda487cf80484dd0af21644a26fd100",
        "0325dbc8b7909c0934a4779bdb0a89c99145a8fb9f02de93ca940d2e0d78538b062804ff2fa8589dc0651494967e4f5d968ffcac6e0f568c024038298da975ad09dfdb97f615621dcca5969926396eb6033a3240e0a584fc3ab456edd93c4c3ee8531e4b9000840c6b329c97f3875643570be44d3b1d9381fb346d0b1dc052e14a9fe7d5983da45a72cd6e5f81929c3050f2ebde229b2c5e3758e7eee978335fc515a31a8ffa4b9d7bf9913b6df110f3cacb60082e0f01b3e500d04b0740c220fc79cf91a7cfb04face1137a76e892b9b1b8582585f12f6450fef60469665eb1ffcb05e5bd51d57ede8fbb7cde0fd7d558af74cee2b055cd9b297e08648dc298b97b51d916d72ba7e1725cb87214",
        "3916eb67ad9fea339489410623391ec3b1772cd63577a4ff9c84ba9bdff6c8e0a6aa2d9f1e762d42c777a9422f6c4b51b96e9b964a10ae2b8acb93da517dcab2f05d41d21d0edadcf1774dc57334be2a80e498b3a86c92949d2b20b0ab619f7a863310d112ec05656fd0ec9818f75bd9159066012ec9110f5c7a0d8e3d3f22add5af2713eaa921a9278b1f1a12ea745b60929d7d3926a4cf86e5e3c4a0647e3c896d7640013f4cc043cf5652e5e2c8a0a7d81b63a53ca9aa8606336660539522517ccf0a99b372c6282d0f15d7f7fe6450aee3727dd512b5b3005455e0a1bd97d10ca8d6248407ab55f95909b07a126f8684b6b5067c525b76328675a8d16dd9c8cda2c4311c5d01606814589e9481b972d3600655f585eacb348bc928f629d40c8ff152ce64ba7abddf33096d5f35826b56a40a900251ada82382ec0752fc318b4db466f27342be74fff6827b5a608e4f278cb1a1bb9ec571f45ca0758e5073f30ac98c1577c13772bea8672005850b6006ed1a869095ddc4152621e59aa2f8566323823d4951c40520a130ca4982f8501fc4c7d58cab130dc31166f0cb1369cd58926f9e8348f664c017f012b7e334abe905769b03be2037515e0a650d00b28da4477d4e913372e68714fdd875922fb3f7828d3d8b6a0a30b1d3ee902c7f693f5e8b221486f758da419318b4daa3e0a2916fb3b33f209978e7a374ab080b88e00136f5f31af3090a52a3b5f99942ccffb6fadfd72f206a1474a8338fa3385d01d9f52c2c2d11758edff9c904e8674bba90c552c65bc0e21cd3757aaa7e4a151f6010535e6bea9c9df38f2e39762ef2045075426a16d46152226368081e7bc8a4932b8b40105a8e0f0feec53137b98cba38a9d2d3daad931ef4175c9f4f362d343143a7cfc7421e08f0b052f23d074e1e68957a9cc83f6c70f97233c4d95ab91330b2c60127629590ed29e7e9c4074eed83c1d9e9b76b174cfcf6439db077017988d34881816e70279e69ff7c4995b850298380736103db39b214420c989a4d85ef4623576f06f8b1012513611d496c3112dd7dde930d3e710a25b0dc1efee5044099da23040966609e16d14d55d2152ee0429bef62129a642e95cb81f4e1f979b78b2cbc57735014562b9bb7afe2685d009fc07cacbb1819d4d0caea3596ce53a1f7d2c51d220763bf7e6d85634eab75873c8fea500f50f48495f0e7a62f1369849bf6a7e1e2a317aa29a014e9f92286ba79ed6505ea0fdd7535076a164c291e7850113facf571d5091c75fc6dd1dfb60f6e67e5087447c1a7051cdc7a362b7c539ba85e963351b0033277701d1d1e164cbc5298fedddd3a8681cdda74f3b9d3b1ea37f0c8599fc7968c646944f0cb3024c20be89b281c4543cb3ecad1594ccb528b41686918ebf6d538eba1e0c80a45ebcd78726e1c7530a9deb4ebeaf683cd094e3030e1ed41c0d67e028d82a79be11e94a90fe8e5e3f43d73e6e9ece621ff8e9ff6fac7ec85cf5d1bbda10042a17cc1ec868bb6902034",
    )
)


def is_prime(n):
    """Deterministic for n < 2^64; n is coprime to the primes below 1000."""
    if n < 4759123141:
        bases = (2, 7, 61) if n >= 9080191 else ((31, 73) if n >= 1373653 else (2, 3))
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= n:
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


def pollard(n, c=1, stage=0):
    """A nontrivial factor of composite n (coprime to primes below 1000)."""
    y = 2
    r = 1
    q = 1
    g = 1
    steps = 0
    a = 2
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        steps += r
        k = 0
        while k < r and g == 1:
            ys = y
            m = 256 if 256 < r - k else r - k
            if m == 256:
                # Full batch: unrolled eight steps at a time between
                # reductions of the difference product.
                for _ in range(32):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
            else:
                i = 0
                while i < m:
                    j = 8 if 8 < m - i else m - i
                    for _ in range(j):
                        y = (y * y + c) % n
                        q *= x - y
                    q %= n
                    i += j
            steps += m
            g = gcd(q, n)
            k += m
            if g == 1 and stage == 0 and steps >= 6000:
                # First p-1 stage, B = 500 then 2000.
                stage = 1
                for e in _PM1[:2]:
                    a = pow(a, e, n)
                    gg = gcd(a - 1, n)
                    if 1 < gg < n:
                        return gg
                    if gg == n:
                        break
            elif g == 1 and stage == 1 and steps >= 30000:
                # Deeper p-1 stage, continuing the same exponent to B = 8000.
                stage = 2
                a = pow(a, _PM1[2], n)
                gg = gcd(a - 1, n)
                if 1 < gg < n:
                    return gg
        r *= 2
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g == n:
            return pollard(n, c + 1, 2)
    return g


def _factor_into(n, out):
    # n > 1 and coprime to every prime below 1000.
    if n < 1018081:  # below 1009^2, so composite would need a small factor
        out.append(n)
        return
    if is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        _factor_into(root, out)
        _factor_into(root, out)
        return
    d = pollard(n)
    _factor_into(d, out)
    _factor_into(n // d, out)


def factor(n):
    out = []
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if p * p > g:
                # g itself is prime: every smaller prime was already ruled out.
                while n % g == 0:
                    out.append(g)
                    n //= g
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
    if n > 1:
        _factor_into(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1:1 + count]:
        n = int(token)
        line = cache.get(n)
        if line is None:
            line = " ".join(map(str, factor(n)))
            cache[n] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name.rsplit(".", 1)[0] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
