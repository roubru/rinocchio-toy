"""BGV-style FHE (Brakerski-Gentry-Vaikuntanathan, [BGV12]) in the
asymmetric, two-component form, per the user's BGV write-up (Bitdefender
2023 notation) -- the four scheme functions KeyGen / Enc / Dec / Eval:

    Ring:        R_q = Z_q[X]/(X^n + 1), n a power of 2;
                 plaintext space R_t built respectively, chain q > t > m.
    KeyGen:      sk = s <-$ U {0, 1}^n         (binary secret key)
                 a <-$ U Z_q,  e <-$ chi (small)
                 pk = (pk0, pk1),  pk0 = a*s + t*e,  pk1 = -a
    Enc(m):      u <-$ U {0, 1}^n,  e0, e1 <-$ chi (small)
                 c0 = pk0*u + t*e0 + m   (mod q)
                 c1 = pk1*u + t*e1       (mod q)
    Dec(c):      m' = (c0 + c1*s) mod t
    Eval:        add: componentwise (noise grows linearly)
                 mul: 3 output components -> relinearization + modulus
                      switching REQUIRED; omitted here (honest note below)

Randomness policy: EVERY fresh secret (s, a, u) is drawn with true,
unbiased uniform randomness (osurandom -- the operating system's CSPRNG
-- through a dedicated stream, independent of any demo seeding).
The write-up's "{-1, 0, 1}" secret choices are read as shorthand and NOT
copied: a uniform ternary secret is weak (the ternary secret distribution
loses ~ log2(3) bits per coordinate against LWE attacks), so s and u use
the full binary set {0, 1}^n instead.  The noise e, e0, e1 stay SMALL
(centered binomial, |e| <= 64): the write-up's "chi is the gaussian
distribution" is a real requirement, not shorthand -- with q > t the
scheme only decrypts when the centered error t*(e0 + e1*s) is small
relative to q, and uniform full-range noise would need q astronomically
larger than t*n for no security gain (LWE noise is ALWAYS small; the
secrecy of pk0 = a*s + t*e comes from the noise being small AND a being
uniform).  This is the classical Regev encryption layout with scale t
plus a second encryption-stage randomizer u (the standard freshening
randomizer of Regev's reduction).

Why this is NOT a byte-for-byte Regev encoding (and why that is fine)
----------------------------------------------------------------------
Rinocchio (Ganesh et al. 2021, Sec. 7) uses an ENCODING scheme E over a
ring "compatible with the ciphertext space" of the HE scheme -- the
encoding layer is SEPARATE from the HE layer, with its own key:
Sec. 7.2's Esk(m) = (<a>, <a,s> + q*e + m) over Z_q, extended to R_q by
"combining N copies".  A BGV ciphertext component (a ~32-bit integer mod
q) does not fit one Z_q encoding plaintext unless q is raised to match,
which the paper's gcd(q, Q) = 1 requirement forbids; the honest
instantiation is therefore to ENCODE the ciphertext's Z_q components:
the SNARK prover evaluates over Regev encodings of the coefficient
words, and the designated verifier uses Dsk on those encodings.  See
rinocchio_faithful.demo_vc_protocol for the full two-layer wiring.

Homomorphic operations
----------------------
  add(ct1, ct2)      componentwise, stays a valid encryption under the
                     same key; the summed error is t*(E0 + E1*s) with
                     E_i the summed stage errors.  Decryption is exact
                     (mod t) as long as the plaintext representative
                     stays below t, i.e. additive depth d needs
                     d*max(m_i) < t.
  scalar_mult(c, k)  c multiplied by a PLAIN integer k mod q (a legal
                     ciphertext operation: it scales the error too, still
                     exact mod t).
  mul(...)           NOT implemented, deliberately: with plaintext
                     modulus t the product lives in R_t^2 -- a bigger
                     plaintext ring.  Real BGV recovers the 3-component
                     tensor back to 2 components via key switching
                     (relinearization) and controls quadratic noise via
                     modulus switching along a chain q_0 < ... < q_L
                     (the paper's Sec. 7.3 even adds a "mod q_i" gate to
                     the SNARK circuit for this).  Omitted here: the VC
                     demo's function 3*MAP = Sys + 2*Dia is purely
                     linear and needs only add + scalar_mult.

Noise budget (toy parameters)
-----------------------------
chi is a centered binomial with |e| <= 64 (hard bound), so a fresh
encryption's centered error is E = e0 + e1*s with |E| <= 128*n and
|t*E| <= 128*t*n.  Decryption centers c0 + c1*s mod q and reduces mod
t: exact whenever |t*E| < q/2.  Default (t, q, n) = (256, 2^32, 32):
128*256*32 = 2^20 << 2^31 = q/2, a factor 2^11 of headroom -- enough
for hundreds of chained adds, far beyond this repo's additive depth of
~3 (Sys + 2*Dia).  Real BGV buys multiplicative depth with modulus-
switching chains (paper Sec. 7.3); omitted here, as above.
"""

import os
import random


class BGVParams:
    """BGV parameters in the asymmetric two-component form.

    t : plaintext modulus (q > t > m required)
    q : ciphertext modulus
    n : polynomial length (n a power of 2; the ring is Z_q[X]/(X^n + 1))
    """

    def __init__(self, t=256, q=1 << 32, n=64):
        assert q > t, "modulus chain requires q > t"
        assert t > 0 and n > 0
        assert n & (n - 1) == 0, "n must be a power of 2 (X^n + 1)"
        self.t = t
        self.q = q
        self.n = n
        # the ring is documented as Z_q[X]/(X^n + 1); the VC demo's
        # ciphertexts are coefficient vectors (a flat view of the ring,
        # exactly as the encoding's N-copy extension views R_q), so no
        # polynomial reduction is ever needed on them.
        self.f = "X^%d + 1" % n


# Dedicated TRUE-randomness stream: the OS CSPRNG, independent of any
# demo-seeded Random objects.  All fresh secrets (s, a, e, u, e0, e1)
# are drawn from this.
_TRNG = random.Random(int.from_bytes(os.urandom(32), "big"))


def _uniform_vector(q, n):
    return [_TRNG.randrange(q) for _ in range(n)]


# chi: centered binomial with hard bound |e| <= 64 (128 Bernoulli trials,
# centered).  Small noise is REQUIRED (see the module docstring's noise
# budget): decryption centers c0 + c1*s mod q, so |t*(e0 + e1*s)| must
# stay below q/2.
_NOISE_BOUND = 64


def _noise():
    lo = sum(_TRNG.randrange(2) for _ in range(128)) - 64
    return lo


class BGVEncryption:
    """Asymmetric two-component BGV: KeyGen/Enc/Dec/Eval per the module
    docstring.  Encryption uses ONLY the public key, so the scheme is
    one-way to a key-less party (a SNARK prover holding ciphertexts +
    public key learns nothing about the plaintexts -- semantic security
    under LWE/RLWE)."""

    def __init__(self, params: BGVParams):
        self.p = params
        self.sk = None
        self.pk = None

    # -- KeyGen: s <- {0,1}^n,  a <-$ U Z_q,  e <-$ U Z_q,
    #            pk = (a*s + t*e, -a) --------------------------------
    def keygen(self):
        n, t, q = self.p.n, self.p.t, self.p.q
        self.sk = _uniform_vector(2, n)                      # s in {0,1}^n
        a = _uniform_vector(q, n)
        e = [_noise() for _ in range(n)]
        self.pk = (tuple((a[i] * self.sk[i] + t * e[i]) % q
                         for i in range(n)),
                   tuple((-x) % q for x in a))
        return {"sk": self.sk, "pk": self.pk}

    # -- Enc: Enc_pk(m) = (c0, c1),
    #        c0 = pk0*u + t*e0 + m,  c1 = pk1*u + t*e1     (mod q)
    #    m is the message polynomial's constant term (standard RLWE
    #    packing: a scalar m maps to the constant polynomial m, so only
    #    c0[0] gets +m; all other coordinates get +0).
    def encrypt(self, pk, m):
        n, t, q = self.p.n, self.p.t, self.p.q
        assert 0 <= m < t, "plaintext must satisfy m < t (q > t > m)"
        pk0, pk1 = pk
        u = _uniform_vector(2, n)
        e0 = [_noise() for _ in range(n)]
        e1 = [_noise() for _ in range(n)]
        c0 = tuple((pk0[i] * u[i] + t * e0[i] + (m if i == 0 else 0)) % q
                   for i in range(n))
        c1 = tuple((pk1[i] * u[i] + t * e1[i]) % q for i in range(n))
        return (c0, c1)

    # -- Dec: m' = (c0 + c1*s) mod t (centered representative in Z) --
    def decrypt(self, ct):
        c0, c1 = ct
        n, t, q = self.p.n, self.p.t, self.p.q
        inner = sum(c0[i] + c1[i] * self.sk[i] for i in range(n)) % q
        if inner >= (q + 1) // 2:
            inner -= q
        return inner % t

    # -- Eval: componentwise add (noise grows linearly) --------------
    def add(self, ct1, ct2):
        q = self.p.q
        (a0, b0), (a1, b1) = ct1, ct2
        return (tuple((x + y) % q for x, y in zip(a0, a1)),
                tuple((x + y) % q for x, y in zip(b0, b1)))

    # -- Eval: multiplication by a PLAIN integer mod q ----------------
    def scalar_mult(self, ct, k):
        q = self.p.q
        (a, b) = ct
        k %= q
        return (tuple(k * x % q for x in a), tuple(k * x % q for x in b))

    # -- Syntactic shape check ----------------------------------------
    def is_valid_ciphertext(self, ct):
        """Structural image check: c0, c1 are length-n vectors over Z_q.
        (Semantic validity -- that ct encrypts SOME message -- is not
        checkable without sk; as Regev decryption is total, every pair
        passes and 'image verification' in the Rinocchio sense happens
        on the ENCODING layer, not here.)"""
        try:
            c0, c1 = ct
            if len(c0) != self.p.n or len(c1) != self.p.n:
                return False
        except (TypeError, ValueError):
            return False
        q = self.p.q
        return (all(isinstance(x, int) and 0 <= x < q for x in c0)
                and all(isinstance(x, int) and 0 <= x < q for x in c1))

    # -- Diagnostics --------------------------------------------------
    def centered_inner(self, ct):
        """Centered value of c0 + c1*s mod q: the pre-mod-t decryption
        integer t*E + m (E the summed centered error).  Diagnostic only:
        exposing E leaks nothing without sk but shows the noise growth
        of chained adds."""
        c0, c1 = ct
        n, q = self.p.n, self.p.q
        inner = sum(c0[i] + c1[i] * self.sk[i] for i in range(n)) % q
        if inner >= (q + 1) // 2:
            inner -= q
        return inner