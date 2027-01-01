"""BGV-style FHE (Brakerski-Gentry-Vaikuntanathan, [BGV12]) in the
asymmetric, two-component form, per the user's BGV write-up (Bitdefender
2023 notation) -- the four scheme functions KeyGen / Enc / Dec / Eval:

    Ring:        R_q = Z_q[X]/(X^n + 1), n a power of 2;
                 plaintext space R_t built respectively, chain q > t > m.
    KeyGen:      sk = s <-$ U {-1, 0, 1}[X]   (ternary secret polynomial)
                 a <-$ U R_q,  e <-$ chi   (small, coefficient-wise)
                 pk = (pk0, pk1),  pk0 = a*s + t*e,  pk1 = -a
    Enc(m):      m(X) <- R_t ANY plaintext ring element (an integer m
                 is the constant-polynomial encoding, kept for scalar
                 readability),  u <-$ U {0, 1}[X],  e0, e1 <-$ chi
                 c0 = pk0*u + t*e0 + m   (mod X^n + 1, mod q)
                 c1 = pk1*u + t*e1       (mod q)
    Dec(c):      m' = (c0 + c1*s) mod t, coefficient-wise centered
    Eval:        add: componentwise (noise grows linearly)
                 mul: 3 output components -> reduced back to 2 by
                      RELINEARIZATION (key switching against a public
                      relinearization key evk); modulus switching is
                      deliberately NOT implemented (honest note below)

Randomness policy: EVERY fresh secret (s, a, u) is drawn with true,
unbiased uniform randomness via secrets.SystemRandom -- a FRESH CSPRNG
draw per call (getrandbits over the OS entropy pool), NOT a single
os.urandom-seeded Random reused across draws -- independent of any demo
seeding.
The secret s is TERNARY {-1, 0, 1}, the usual homomorphic-encryption
choice (an earlier revision used binary {0, 1}^n instead, claiming the
ternary distribution "loses ~log2(3) bits per coordinate" -- that was
backwards: binary carries 1 bit per coordinate of entropy, ternary
log2(3) ~ 1.58, so ternary is the STRONGER per-coordinate choice).
Ternary also keeps the relin-key message coefficients of s^2 within the
slot-decomposition range with less slack.  The noise e, e0, e1 stay SMALL
(centered binomial, |e| <= 64): the write-up's "chi is the gaussian
distribution" is a real requirement, not shorthand -- with q > t the
scheme only decrypts when the centered error is small relative to q, and
uniform full-range noise would need q astronomically larger than t*n for
no security gain (LWE noise is ALWAYS small; the secrecy of
pk0 = a*s + t*e comes from the noise being small AND a being uniform).

Why this is NOT a byte-for-byte Regev encoding (and why that is fine)
----------------------------------------------------------------------
Rinocchio (Ganesh et al. 2021, Sec. 7) uses an ENCODING scheme E over a
ring "compatible with the ciphertext space" of the HE scheme -- the
encoding layer is SEPARATE from the HE layer, with its own key.  The
honest instantiation is therefore to ENCODE the ciphertext's Z_q
components: the SNARK prover evaluates over Regev encodings of the
coefficient words, and the designated verifier uses Dsk on those
encodings.  See rinocchio_faithful.demo_vc_protocol for the wiring.

Homomorphic operations
----------------------
  add(ct1, ct2)      componentwise polynomial addition; stays a valid
                     encryption under the same key.  Decryption is exact
                     (mod t) as long as every centered coefficient stays
                     below q/2.
  scalar_mult(c, k)  c multiplied by a PLAIN integer k mod q (a legal
                     ciphertext operation: it scales the error too).
  multiply(c1, c2)   ciphertext*ciphertext in R_q, depth 1 per call.
                     The raw product is a 3-component tensor
                     (d0 = c0*c0', d1 = c0*c1' + c1*c0', d2 = c1*c1',
                     products negacyclic); RELINEARIZATION folds (d1, d2)
                     back into a 2-component encryption of the product
                     by key switching against the public key evk.
  modulus switching  NOT implemented: it moves ciphertexts between
                     moduli q_i to keep absolute noise bounded across
                     chains.  With the multiply-capable moduli below,
                     a few multiplication levels need no switching.

Relinearization (key switching)
-------------------------------
The switch key is a list of digit slots.  Slot k encrypts the SQUARE of
the secret, scaled by the digit weight: its message is s^2 * B^k mod q
(s^2 is the exact negacyclic square of the ternary secret polynomial --
its coefficients are bounded by 2n; the message is never DECRYPTED mod t
-- it is folded homomorphically, so no t > n restriction is needed),
and its "encryption" is a fresh LWE sample under the SAME secret s:

    A_k <-$ U R_q,   E_k <-$ chi,   B_k = A_k * s + t*E_k + s^2*B^k.

A_k uniform and E_k small make every slot an LWE encryption of its
message (no secret information beyond s^2*B^k, which is public once the
relin key is public).  NOTE: a NOISELESS key would leak s -- differences
of two noiseless slots are (A_k - A_j)*s -- so the slot noise is kept.

Decomposition: the tensor component d2 (a full-size polynomial) is split
into base-B digit POLYNOMIALS d2_k (each coefficient in [0, B)), so
d2 = sum_k B^k * d2_k over the integers.  The switch then adds the
polynomial products

    c0 += sum_k d2_k * B_k,      c1 -= sum_k d2_k * A_k.

Decrypting the result, the d2_k * A_k part cancels against c1*s exactly
(the key's A_k*s term), and what survives from the slot messages is
    sum_k B^k * d2_k * s^2 = d2 * s^2,
which is exactly the extra s^2 factor the tensor product introduced --
the fold that turns the 3-component tensor into a 2-component
encryption of the product.  The only noise add-ons are the slot noises
d2_k * t*E_k: per slot the coefficients are bounded by n*B*t*64, and
ALL nd slots together by nd*n*B*t*64 -- SMALL next to the tensor terms
because the digits are base-B, not full-size.

Noise budget (multiply-capable toy parameters)
----------------------------------------------
chi is a centered binomial with |e| <= 64 (hard bound).  Decryption
centers c0 + c1*s mod q coefficient-wise and reduces mod t: exact
whenever every centered coefficient is below q/2.  The binding budget
after one multiplication is the key-switch term: each of the nd digit
slots (nd = 8 at q ~ 2^56 with base 2^8 -- the digit slots must NOT be
dropped from the count) contributes n*B*t*64, i.e. the total is
nd*n*B*t*64 (B = 2^8, t = 2^8, n = 32, nd = 8 -> 2^32).  The defaults
for multiplication (t = 2^8, q = 2^56, n = 32) still leave a margin of
many orders of magnitude, verified empirically by the tests rather
than trusted from the algebra alone.  The additive-only demo parameters
(t = 2^8, q = 2^32) keep hundreds of adds of headroom.
"""

import os
import random
import secrets as _secrets


def _pmul(f, g, n, q):
    """Negacyclic product in R_q = Z_q[X]/(X^n + 1) (module level, so
    public static evaluators can reuse it without an instance)."""
    out = [0] * n
    for i, fi in enumerate(f):
        if fi == 0:
            continue
        for j, gj in enumerate(g):
            if gj == 0:
                continue
            k = i + j
            v = fi * gj % q
            # reduce X^n = -1 with the sign applied to the product
            out[k if k < n else k - n] += v if k < n else -v
    return tuple(x % q for x in out)


def _decompose_coeffs(coeffs, n, q, base_bits=8):
    """Unsigned little-endian base-2^base_bits digits of the canonical
    residues coeffs[i] mod q in [0, q): digit vector list, slot k least
    significant (k = 0), each digit in [0, 2^base_bits), padding slots
    zero, sum_k 256^k * d_k == the residue exactly over Z."""
    B, nd, _m, _cov = relin_layout(q, base_bits)
    digs = [[0] * n for _ in range(nd)]
    for i in range(n):
        v = _center(coeffs[i], q) % q          # in [0, q)
        k = 0
        while v != 0:
            digs[k][i] = v % B
            v //= B
            k += 1
    return digs


class BGVParams:
    """BGV parameters in the asymmetric two-component form.

    t : plaintext modulus (q > t > m required)
    q : ciphertext modulus
    n : polynomial length (n a power of 2; the ring is Z_q[X]/(X^n + 1))
    """

    def __init__(self, t=256, q=1 << 32, n=32):
        # explicit exceptions, NOT asserts: parameter guards must not
        # disappear under `python3 -O`
        if q <= t:
            raise ValueError("modulus chain requires q > t")
        if not (t > 0 and n > 0):
            raise ValueError("t and n must be positive")
        if n & (n - 1) != 0:
            raise ValueError("n must be a power of 2 (X^n + 1)")
        self.t = t
        self.q = q
        self.n = n
        self.f = "X^%d + 1" % n


# Dedicated TRUE-randomness source: a FRESH CSPRNG draw per call
# (secrets.SystemRandom -- getrandbits over the OS entropy pool), NOT a
# seeded Random reused across draws.  All fresh secrets (s, a, u, e) are
# drawn from this, independent of any demo-seeded Random objects.
_TRNG = _secrets.SystemRandom()


def _uniform_vector(q, n):
    return [_TRNG.randrange(q) for _ in range(n)]


def _noise():
    # chi: centered binomial, |e| <= 64 (128 Bernoulli trials, centered).
    return sum(_TRNG.randrange(2) for _ in range(128)) - 64


def _center(v, q):
    return v - q if v >= (q + 1) // 2 else v


def relin_layout(q, base_bits=8):
    """Canonical digit-slot layout shared by setup, evaluation and tests.

    Returns (base, nd, m, covered): `base` = 2^base_bits, `nd` = number
    of slots (baseline expression (q-1).bit_length()//base_bits + 1, so
    Demo 3 with q ~ 2^56 and base 256 gets nd = 8), `m` =
    (q-1).bit_length() = 57 for Demo 3, and `covered` = nd*base_bits --
    the number of coefficient bits the slots cover.  For Demo 3 the
    canonical residue v in [0, q) needs m = 57 bits, i.e. seven full
    bytes plus a one-bit top digit; `covered` can exceed `m`, the
    leading slots then carry zero.  Callers must keep those padding
    slots zero (the Stage B circuit constrains them)."""
    base_bits = int(base_bits)
    if base_bits <= 0:
        raise ValueError("base_bits must be positive")
    m = (q - 1).bit_length()
    nd = m // base_bits + 1
    return 1 << base_bits, nd, m, nd * base_bits


class BGVEncryption:
    """Asymmetric two-component BGV over R_q = Z_q[X]/(X^n + 1).

    Encryption uses ONLY the public key, so the scheme is one-way to a
    key-less party (a SNARK prover holding ciphertexts + public key
    learns nothing about the plaintexts -- semantic security under
    RLWE)."""

    def __init__(self, params: BGVParams):
        self.p = params
        self.sk = None
        self.pk = None
        self._evk = None
        self._relin_base_bits = 8

    # -- negacyclic polynomial multiplication over Z_q --------------------
    def _pmul(self, f, g):
        return _pmul(f, g, self.p.n, self.p.q)

    # -- KeyGen: s <-$ U {-1,0,1}[X], a <-$ U R_q, e <-$ chi,
    #            pk = (a*s + t*e, -a) -------------------------------------
    def keygen(self):
        # A fresh secret invalidates ANY relinearization key built under
        # the previous one: the evk slots encrypt s^2 of the OLD s, so
        # keeping them would silently corrupt every key switch.
        self._evk = None
        self._relin_base_bits = 8
        n, t, q = self.p.n, self.p.t, self.p.q
        # s in {-1, 0, 1}^n (ternary, the usual HE choice; log2(3) ~ 1.58
        # bits per coordinate, MORE entropy than the old binary choice)
        self.sk = [_TRNG.choice((-1, 0, 1)) for _ in range(n)]
        a = _uniform_vector(q, n)
        e = [_noise() for _ in range(n)]
        as_ = self._pmul(a, self.sk)
        self.pk = (tuple((as_[i] + t * e[i]) % q for i in range(n)),
                   tuple((-x) % q for x in a))
        return {"sk": self.sk, "pk": self.pk}

    # -- secret square s^2 (exact negacyclic square; for a TERNARY
    # secret each product s_i*s_j is in {-1, 0, 1} and each output
    # coefficient sums at most 2n terms, so |coeff| <= 2n) ---
    def _secret_square(self):
        n = self.p.n
        s2 = [0] * n
        for i in range(n):
            if self.sk[i] == 0:
                continue
            for j in range(n):
                if self.sk[j] == 0:
                    continue
                k = i + j
                s2[k if k < n else k - n] += (self.sk[i] * self.sk[j]
                                              if k < n
                                              else -self.sk[i] * self.sk[j])
        return s2

    # -- relinearization key: digit slots, slot k encrypts s^2 * B^k ------
    # The key is PUBLIC (published next to pk): a server holding only
    # (pk, evk) can multiply.  Each slot is a fresh LWE sample under the
    # SAME secret s with a small noise, so no slot leaks s beyond the
    # public message s^2 * B^k.  The digit weight B^k is baked into the
    # slot message so the switch needs no per-digit rescaling.
    def relin_key(self, base_bits=8):
        if self.sk is None:
            raise RuntimeError("call keygen() before relin_key()")
        n, q, t = self.p.n, self.p.q, self.p.t
        # NO t > n restriction (review item 9): an earlier version
        # required it because "s^2 coefficients (<= n) must be valid
        # plaintexts", but the key-switching slot's message
        # s^2*B^k mod q is never DECRYPTED mod t -- each slot is just a
        # fresh LWE sample whose message is folded homomorphically, and
        # the fold identity  sum_k B^k * d2_k * s^2 = d2 * s^2  holds
        # over Z_q for ANY message size.  The slot messages only need
        # to live in Z_q, which they always do.
        B, nd, _m, _cov = relin_layout(q, base_bits)
        s2 = self._secret_square()          # SECRET SIDE: keygen only
        evk = []
        pw = 1
        for _ in range(nd):
            msg = [(x * pw) % q for x in s2]
            a_k = _uniform_vector(q, n)
            e_k = [_noise() for _ in range(n)]
            as_k = self._pmul(a_k, self.sk)
            evk.append((tuple(a_k),
                        tuple((as_k[i] + t * e_k[i] + msg[i]) % q
                              for i in range(n))))
            pw = (pw * B) % q
        self._evk = tuple(evk)
        self._relin_base_bits = base_bits
        return self._evk

    # -- base-B decomposition of coefficients into digit polys --------------
    # Thin wrapper over the module-level _decompose_coeffs (unsigned
    # little-endian digits of the canonical residue, layout from the
    # shared relin_layout); kept for backwards compatibility.
    def _decompose(self, coeffs):
        return _decompose_coeffs(coeffs, self.p.n, self.p.q,
                                 self._relin_base_bits)

    # -- Eval: ciphertext*ciphertext (one multiplicative level) ------------
    # The tensor and switch run through PUBLIC evaluations that accept
    # only the parameters and the public evaluation key `evk`; the
    # secret square stays in keygen (relin_key) and nothing here touches
    # self.sk, so a server holding only (pk, evk) can multiply.
    @staticmethod
    def tensor_product(ct1, ct2, n, q):
        """Raw 3-component negacyclic tensor product (d0, d1, d2):
        d0 = c0*c0', d1 = c0*c1' + c1*c0', d2 = c1*c1'.  Public."""
        c0_1, c1_1 = ct1
        c0_2, c1_2 = ct2
        d0 = _pmul(c0_1, c0_2, n, q)
        d1 = tuple((x + y) % q for x, y in zip(_pmul(c0_1, c1_2, n, q),
                                               _pmul(c1_1, c0_2, n, q)))
        d2 = _pmul(c1_1, c1_2, n, q)
        return d0, d1, d2

    @staticmethod
    def relin_switch(d0, d1, d2, evk, n, q, base_bits=8):
        """Public key-switching fold of d2 into (d0, d1) under the
        PUBLIC evaluation key evk (slot k is (A_k, B_k) with
        B_k = A_k*s + t*E_k + s^2*B^k, the weight B^k baked in once).
        The digits d2_k are the unsigned little-endian base-B digits of
        the canonical residues; adding the polynomial products

            c0 += sum_k d2_k*B_k,    c1 -= sum_k d2_k*A_k

        makes decryption see, on top of the tensor decryption,

            sum_k d2_k*(A_k*s + t*E_k + s^2*B^k) - sum_k d2_k*A_k*s
          = small key-switch noise + s^2 * sum_k B^k*d2_k
          = small key-switch noise + d2*s^2,

        the fold that turns the 3-component tensor into a 2-component
        encryption of the product.  Public: takes no secret input."""
        _B, nd, _m, _cov = relin_layout(q, base_bits)
        # exact shape validation: a short or malformed evaluation key
        # must be REFUSED, never silently truncated (the old evk[:nd]
        # accepted short lists and dropped the top digit slots)
        if len(evk) != nd:
            raise ValueError(
                f"evaluation key has {len(evk)} slots but the layout "
                f"for q={q}, base_bits={base_bits} requires exactly "
                f"{nd}; call relin_key() with the current parameters")
        for k, slot in enumerate(evk):
            try:
                a_k, b_k = slot
            except (TypeError, ValueError):
                raise ValueError(
                    f"evaluation key slot {k} must be a (A_k, B_k) pair")
            if len(a_k) != n or len(b_k) != n:
                raise ValueError(
                    f"evaluation key slot {k} must hold length-{n} "
                    "polynomials")
        digs = _decompose_coeffs(d2, n, q, base_bits)
        c0 = list(d0)
        c1 = list(d1)
        for k, (a_k, b_k) in enumerate(evk):
            d_k = [digs[k][i] for i in range(n)]
            if not any(d_k):
                continue
            pb = _pmul(d_k, b_k, n, q)
            pa = _pmul(d_k, a_k, n, q)
            for i in range(n):
                c0[i] = (c0[i] + pb[i]) % q
                c1[i] = (c1[i] - pa[i]) % q
        return (tuple(x % q for x in c0), tuple(x % q for x in c1))

    def multiply(self, ct1, ct2):
        """Enc(m1*m2) from Enc(m1), Enc(m2): negacyclic tensor product
        followed by key switching (relinearization) back to two
        components, through the same public routines the Stage B proof
        exercises."""
        if self._evk is None:
            raise RuntimeError(
                "no current relinearization key: keygen() invalidates "
                "the evaluation key -- call relin_key() again before "
                "multiply()")
        n, q = self.p.n, self.p.q
        d0, d1, d2 = self.tensor_product(ct1, ct2, n, q)
        return self.relin_switch(d0, d1, d2, self._evk, n, q,
                                 self._relin_base_bits)

    # -- message normalization ---------------------------------------------
    def _as_message(self, m):
        """Messages are ARBITRARY ring elements m(X) in R_t =
        Z_t[X]/(X^n+1), given as an n-vector of coefficients mod t.
        A plain integer m is accepted as the constant-polynomial encoding
        (the trivial encoding kept for scalar readability)."""
        if isinstance(m, int):
            if not (0 <= m < self.p.t):
                raise ValueError("plaintext must satisfy m < t (q > t > m)")
            return (m,) + (0,) * (self.p.n - 1)
        msg = tuple(m)
        if len(msg) != self.p.n:
            raise ValueError("message polynomial has n coefficients")
        if not all(isinstance(x, int) and 0 <= x < self.p.t for x in msg):
            raise ValueError("message coefficients must be in Z_t")
        return msg

    # -- Enc: Enc_pk(m) = (c0, c1),
    #        c0 = pk0*u + t*e0 + m,  c1 = pk1*u + t*e1     (mod X^n + 1)
    #    m(X) is any plaintext ring element (integers map to the constant
    #    polynomial).
    def encrypt(self, pk, m):
        n, t, q = self.p.n, self.p.t, self.p.q
        msg = self._as_message(m)
        pk0, pk1 = pk
        u = _uniform_vector(2, n)
        e0 = [_noise() for _ in range(n)]
        e1 = [_noise() for _ in range(n)]
        pk0u = self._pmul(pk0, u)
        pk1u = self._pmul(pk1, u)
        c0 = [(pk0u[i] + t * e0[i] + msg[i]) % q for i in range(n)]
        c1 = [(pk1u[i] + t * e1[i]) % q for i in range(n)]
        return (tuple(c0), tuple(c1))

    # -- Dec: m' = (c0 + c1*s) mod t, coefficient-wise (centered) ---------
    def decrypt(self, ct):
        """Full plaintext polynomial (all n coefficients mod t).  The
        constant term of the result is the scalar a scalar message was
        encrypted as."""
        return self.decrypt_all(ct)

    def decrypt_all(self, ct):
        """All coefficients of the centered decryption, as residues mod t.
        Diagnostics/tests: verify the non-message coefficients stay 0."""
        c0, c1 = ct
        q, t = self.p.q, self.p.t
        c1s = self._pmul(c1, self.sk)
        return tuple(_center((c0[i] + c1s[i]) % q, q) % t
                     for i in range(self.p.n))

    # -- Eval: componentwise add (noise grows linearly) --------------------
    def add(self, ct1, ct2):
        q = self.p.q
        (a0, b0), (a1, b1) = ct1, ct2
        return (tuple((x + y) % q for x, y in zip(a0, a1)),
                tuple((x + y) % q for x, y in zip(b0, b1)))

    # -- Eval: multiplication by a PLAIN integer mod q ---------------------
    def scalar_mult(self, ct, k):
        q = self.p.q
        (a, b) = ct
        k %= q
        return (tuple(k * x % q for x in a), tuple(k * x % q for x in b))

    # -- Syntactic shape check ---------------------------------------------
    def is_valid_ciphertext(self, ct):
        """Structural image check: c0, c1 are length-n polynomials over
        Z_q.  (Semantic validity -- that ct encrypts SOME message -- is
        not checkable without sk; 'image verification' in the Rinocchio
        sense happens on the ENCODING layer, not here.)"""
        try:
            c0, c1 = ct
            if len(c0) != self.p.n or len(c1) != self.p.n:
                return False
        except (TypeError, ValueError):
            return False
        q = self.p.q
        return (all(isinstance(x, int) and 0 <= x < q for x in c0)
                and all(isinstance(x, int) and 0 <= x < q for x in c1))

    # -- Diagnostics -------------------------------------------------------
    def centered_inner(self, ct):
        """Centered decryption coefficients (c0 + c1*s mod q, centered):
        t*E + m per coordinate (E the summed centered error).  Diagnostic
        only: exposes nothing without sk but shows noise growth."""
        c0, c1 = ct
        q = self.p.q
        c1s = self._pmul(c1, self.sk)
        return tuple(_center((c0[i] + c1s[i]) % q, q)
                     for i in range(self.p.n))