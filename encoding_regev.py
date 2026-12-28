"""Regev-style encoding (Section 7.2 of Ganesh et al. 2021) as a drop-in
replacement for the identity encoding in rinocchio.py.

Parameters Gamma = (q, Q, n, alpha):
  q     : plaintext modulus (here 256, matching the GR(2^8,2) coefficient ring)
  Q     : ciphertext modulus with gcd(q, Q) = 1 (here a 61-bit prime)
  n     : LWE dimension
  alpha : noise ratio, sigma = Q * alpha

Encoding exactly as written in the paper (same scheme as [GMNO18, Nit19]):
    Gen:    s <- Z_q^n,                          sk = s
    Esk(m): a <- Z_Q^n,  e <- chi_sigma(Z_q),   C = (<a>, <a,s> + q*e + m)
    Dsk(C): m = (c1 - <a,s>) mod q
The q-scaling of the noise makes decoding EXACT modulo q: the plaintext slot
is m itself (unit-width window in Z_Q), so there is no rounding and no
ambiguity.  Correctness under linear homomorphisms holds as long as the
accumulated noise stays below Q/2; the single final reduction mod q then
recovers sum c_i m_i exactly.

Noise budget: each homomorphic scalar multiplication by c in Z_q multiplies
the accumulated noise by at most q-1, so a linear circuit of depth d
accumulates at most (q-1)^d * n * sigma noise (factor n from summing
coordinate noise).  The constructor asserts (q-1)^depth * n * sigma < Q/4.

Homomorphic operations (Def. 6, "linearly homomorphic"):
    sum_i c_i * Enc(m_i) = Enc(sum_i c_i * m_i),  c_i in Z_q
There is deliberately NO homomorphic multiplication of two encodings --
that is exactly what makes the encoding linear-only.  The verifier uses the
secret key only for the two oracle checks of Def. 6:
  * image verification:  is C a valid encoding of the claimed plaintext?
    Here: decode with sk and compare against the claimed plaintext.
  * quadratic root detection: decode all encodings and check the quadratic
    relation on the plaintexts.
Both are implemented via decode()/decode_all().
"""

import math
import random


def _q_half(q):
    return (q + 1) // 2


class RegevParams:
    """Gamma = (q, Q, n, alpha) with the paper's requirement gcd(q, Q) = 1."""

    def __init__(self, q=256, Q=(1 << 61) - 1, n=64, depth=3,
                 sigma=None, alpha=None):
        assert math.gcd(q, Q) == 1, "paper requires gcd(q, Q) = 1"
        self.q = q
        self.Q = Q
        self.n = n
        self.depth = depth
        # Worst-case accumulated noise over a depth-d linear circuit with
        # coefficients in Z_q:  (q-1)^d * n * sigma must stay below Q/2 so
        # that reducing the noisy plaintext mod q is exact.  The default
        # sigma leaves a factor-4 safety margin.
        bound = (q - 1) ** depth * n
        if sigma is None:
            sigma = Q // (4 * bound)
        self.sigma = sigma
        self.alpha = sigma / Q
        assert sigma * bound < Q // 4, "increase Q or reduce depth for these params"


class RegevEncoding:
    """(Gen, Esk, Dsk, Eval, in_image) for the Regev-style encoding.

    An optional `rng` can be injected for reproducible runs; by default the
    global `random` module is used (unseeded, i.e. unpredictable)."""

    def __init__(self, params: RegevParams, rng=None):
        self.p = params
        self.sk = None
        self.rng = rng if rng is not None else random

    def _randrange(self, n):
        return self.rng.randrange(n)

    # -- Gen(1^kappa, Gamma) ---------------------------------------------------
    def gen(self):
        # Paper: s <- Z_q^n (secret key over the plaintext ring, not Z_Q).
        self.sk = [self._randrange(self.p.q) for _ in range(self.p.n)]
        return {"sk": self.sk}, {"n": self.p.n, "Q": self.p.Q}

    # -- noise: chi_sigma(Z_q) ---------------------------------------------------
    def _noise(self):
        # Centered discrete-Gaussian stand-in with std ~ sigma: sum of two
        # scaled centered binomials.  std(Binomial(b, 1/2) centered) =
        # sqrt(b)/2, so scaling each by 2*sigma/sqrt(b) gives std ~ sigma.
        # The result is clamped to [0, q): the paper samples e <- Z_q, and
        # with e in [0, q) the term q*e never wraps the plaintext slot, so
        # decoding is exact regardless of the noise magnitude.
        sigma = self.p.sigma
        b = 64
        scale = 2.0 * sigma / (b ** 0.5)
        lo = sum(self._randrange(2) for _ in range(b)) - b // 2
        hi = sum(self._randrange(2) for _ in range(b)) - b // 2
        e = int(round((lo + hi) * scale))
        q = self.p.q
        # fold into [0, q) (e is periodic mod q for the purpose of q*e mod Q
        # only up to multiples of Q -- but q*e mod Q with e in [0,q) spans a
        # full q^2 window, still far below Q/2 for our parameters).
        # NOTE: e is a POSITIVE integer in [0, q), so a linear combination
        # with signed coefficients c_i accumulates noise sum_i c_i * q * e_i
        # which may be NEGATIVE.  Callers building such combinations must
        # keep the accumulated inner value signed and reduce mod Q only
        # once at the very end: reducing per-term wraps each negative noise
        # contribution separately and can flip the decoded plaintext by one.
        return e % q

    # -- Esk(m):  C = (<a>, <a,s> + q*e + m mod Q) ------------------------------
    def encode(self, m):
        p = self.p
        m = int(m) % p.q
        a = [self._randrange(p.Q) for _ in range(p.n)]
        e = self._noise()
        inner = (sum(ai * si for ai, si in zip(a, self.sk))
                 + p.q * e + m) % p.Q
        return (tuple(a), inner)

    # -- Dsk(C):  m = (c1 - <a,s>) mod q -----------------------------------------
    def decode(self, C):
        """Exact decryption m = (c1 - <a,s>) mod q, taken on the CENTERED
        representative of the inner value.  Regev decryption is
        total (it succeeds for any ciphertext), so 'image verification' in
        the paper's sense is implemented by the verifier as: decode with sk
        and compare the plaintext against the claimed/plaintext-level value.
        Soundness against forgeries does NOT come from rejecting out-of-image
        ciphertexts but from the linear-only extractability conjecture
        ([GMNO18], [BISW17], [BISW18]): a forger who cannot compute Enc of
        the required value cannot make the extracted plaintext satisfy the
        quadratic relation except with negligible probability.

        Centering is REQUIRED for homomorphic correctness: a linear
        combination with signed coefficients (e.g. GR multiplication
        matrices with negative entries) has true inner value q*E + M that
        can be NEGATIVE, while the ciphertext stores it in [0, Q).  Since
        Q % q = 255 != 0, the [0, Q) representative of a negative true value
        decodes to M - 1 (mod q) -- an off-by-one.  Whenever |q*E + M| < Q/2
        (the noise budget's whole point) the centered representative IS the
        true integer, so reducing it mod q recovers M exactly."""
        p = self.p
        a, c1 = C
        inner = (c1 - sum(ai * si for ai, si in zip(a, self.sk))) % p.Q
        if inner >= (p.Q + 1) // 2:
            inner -= p.Q
        return inner % p.q

    # -- quadratic root detection (Def. 6) ----------------------------------------
    def decode_all(self, encs):
        """Decode a list of encodings with the secret key; the verifier checks
        the quadratic relation on the recovered plaintexts."""
        return [self.decode(C) for C in encs]

    # -- Eval: linear homomorphism (Def. 6) ---------------------------------------
    def eval_linear(self, encs, coeffs):
        """Enc(sum_i c_i m_i) from E(m_1),...,E(m_l) with c_i in Z_q.
        Additions and scalar multiplications only -- never Enc * Enc."""
        p = self.p
        acc_a = None
        acc_c1 = 0
        for enc, c in zip(encs, coeffs):
            a, c1 = enc
            if acc_a is None:
                acc_a = [(c * ai) % p.Q for ai in a]
            else:
                acc_a = [(x + c * y) % p.Q for x, y in zip(acc_a, a)]
            acc_c1 = (acc_c1 + c * c1) % p.Q
        return (tuple(acc_a), acc_c1)

    # -- image verification (Def. 6) ------------------------------------------------
    def in_image(self, C, expected_m=None):
        """Total decryption with sk.  If expected_m is given, also verifies
        that the encoding really is an encoding of that plaintext -- this is
        the practical image-verification oracle used by the verifier."""
        m = self.decode(C)
        return expected_m is None or m == expected_m % self.p.q

    # ---------------------------------------------------------------------------
    # Extended interface used by rinocchio_faithful.py.  Additive only: the
    # methods above keep their exact signatures and behaviour.

    def is_valid_encoding(self, C):
        """Structural image-verification oracle (Dsk-side): check that C is
        syntactically a valid ciphertext for these parameters -- `a` in Z_Q^n
        and c1 in Z_Q.  A ciphertext with an out-of-range component can never
        be produced by Esk (nor by any Z_Q-linear combination of CRS
        ciphertexts).  The *semantic* content of encoding validity is
        carried by the linear-only/extractability conjecture ([GMNO18],
        [BISW17/18]), not by this syntactic test."""
        p = self.p
        try:
            a, c1 = C
        except (TypeError, ValueError):
            return False
        if len(a) != p.n:
            return False
        return all(isinstance(ai, int) and 0 <= ai < p.Q for ai in a) \
            and isinstance(c1, int) and 0 <= c1 < p.Q

    def encode_many(self, ms):
        """Independent encodings [Esk(m_1), ..., Esk(m_k)] -- fresh `a` and
        fresh noise per element (as Esk does), NOT a homomorphic combination."""
        return [self.encode(m) for m in ms]

    def encode_pair(self, m0, m1):
        """Two independent encodings of the two Z_q coefficients (m0, m1) of
        one plaintext ring element (the paper's Ring-LWE-style extension:
        N = 2 copies for a rank-2 GR(2^8,2) element)."""
        return (self.encode(m0), self.encode(m1))


def make_encoding(params: RegevParams):
    enc = RegevEncoding(params)
    sk, pk = enc.gen()
    return enc, pk, sk