"""Regev-style encoding (Section 7.2 of Ganesh et al. 2021) as a drop-in
replacement for the identity encoding in rinocchio.py.

Parameters Gamma = (q, Q, n, lwe_dim, alpha):
  q       : plaintext modulus (here 256, matching the GR(2^8,2)
            coefficient ring); ALL plaintext/ring elements and encoded
            plaintext coefficients are represented in [0, q), and the
            noise e in [-16*sigma, 16*sigma]
            (encoding_regev.noise_support) -- representatives
            documented at _noise and in decode().
  Q       : ciphertext modulus with gcd(q, Q) = 1 (here a 61-bit prime);
            the secret key s and the ciphertext components a, c1 are in
            [0, Q) (revised Sec. 7.2 alignment, format version 3)
  n       : number of independent encoding copies ("slots"): one
            ciphertext per CRT slot
  lwe_dim : LWE secret dimension per copy.  The paper's Sec. 7.2
            extension to Ring-LWE ("combining N copies of the encoding")
            means N copies with the secret dimension left free; earlier
            versions of this code conflated the two (secret dim = ring
            degree) and key serialization packed ONE secret for all
            slots.  With lwe_dim > 1 each slot has its OWN secret
            (format version 4); the default keeps lwe_dim = n (one
            shared secret, old behaviour) -- callers must NOT assume the
            secret dimension is safe: at toy parameters an LWE secret of
            ANY small dimension is recoverable with LLL in seconds
            (tests/test_malicious_prover.py, expected-to-succeed test).
            This is NOT a security estimate; a lattice-estimator run
            has not been performed.
  alpha   : noise ratio, sigma = Q * alpha

Encoding exactly as written in the paper (same scheme as [GMNO18, Nit19]).
Encoding E_sk and decoding D_sk are DISTINCT functions of the secret
sk: E_sk is the prover-side map producing a ciphertext (randomized,
one-way without sk), D_sk is the verifier-side map recovering the
plaintext:
    Gen:    s <- Z_Q^n,                          sk = s
    E_sk(m): a <- Z_Q^n,  e <- chi_sigma(Z_q),
             C = (<a>, <a,s> + q*e + m)          (encoding, Esk in
                                                 encoding_regev terms)
    D_sk(C): m = (c1 - <a,s>) mod q              (decoding, Dsk)
NOTE: the original 2021 Protocol Labs edition writes s <- Z_q^n; both
editions' Sec. 7.2 key generator samples the secret in Z_Q^n.  This code
follows the paper (s in [0, Q)); see docs/paper-mapping.md.
The q-scaling of the noise makes decoding EXACT modulo q: the plaintext slot
is m itself (unit-width window in Z_Q), so there is no rounding and no
ambiguity.  Correctness under linear homomorphisms holds as long as the
accumulated noise stays below Q/2; the single final reduction mod q then
recovers sum c_i m_i exactly.

Noise budget: a plaintext coefficient c multiplies the whole ciphertext,
including the noise, so a linear circuit of depth d accumulates at most
bound * q * support accumulated noise, where
    bound = depth * ((q-1) + (q-1)*lin_coeffs) * lwe_dim
    support = noise_support(sigma) = 16 * sigma (the sampler's HARD
              bound; the sample's std is sqrt(2)*sigma)
and the q factor is essential because each encode contributes q*e, and
an operand with noise E combined by coefficient c carries c*E.  The
constructor asserts bound * q * support < Q/4.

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
import secrets as _secrets


def default_rng():
    """Dedicated TRUE-randomness source for key generation and encoding:
    a FRESH CSPRNG draw per call (secrets.SystemRandom -- getrandbits over
    the OS entropy pool), NOT a single os.urandom-seeded Random reused
    across draws and NOT Python's global `random` module (which other code
    may seed).  Tests and explicitly reproducible demos inject their own
    seeded rng; the DEFAULT must be independent OS-backed randomness."""
    return _secrets.SystemRandom()


def _q_half(q):
    return (q + 1) // 2


# ---------------------------------------------------------------------------
# Shared noise sampler support (ONE definition used by _noise and by every
# parameter/noise-budget computation, so the sampler and the budget can
# never disagree)
# ---------------------------------------------------------------------------

NOISE_BERNOULLI = 64        # centered binomial: 64 Bernoulli trials each


def noise_scale(sigma):
    """Multiplier applied to the raw centered count (lo + hi) of two
    NOISE_BERNOULLI-trial binomials.  A sample is e = (lo + hi) * scale,
    whose std is sqrt(2) * sigma (noise_var), NOT sigma: the scale is
    chosen so that the HARD support is exactly 16*sigma
    (noise_support), which is what every noise budget uses.  Std-
    matching would instead scale by sigma / sqrt(32); it is not used,
    because the budgets are support-based, not std-based."""
    return 2.0 * sigma / (NOISE_BERNOULLI ** 0.5)


def noise_support(sigma):
    """HARD support bound on one _noise() sample: the raw count is in
    [-64, 64], so |e| <= round(64 * scale) = 16*sigma for integer sigma.
    Exact endpoints (+-16*sigma) are attained, e.g. by 128 ones."""
    return int(round(NOISE_BERNOULLI * noise_scale(sigma)))


def noise_var(sigma):
    """Variance of one sample: Var(sum of two centered 64-trial
    binomials) = 2*64/4, scaled by scale^2."""
    return (NOISE_BERNOULLI / 2.0) * noise_scale(sigma) ** 2


class RegevParams:
    """Gamma = (q, Q, n, alpha) with the paper's requirement gcd(q, Q) = 1.

    `lin_coeffs`: the coefficient bound on the LINEAR-HOMOMORPHISM
    coefficients.  Coefficients drawn from Z_q contribute (q-1) per
    term; coefficients of the QRP's plaintext ring (e.g. the BGV
    ciphertext-ring elements in encoding_ring_mult.py) contribute up to
    (q-1)*lin_coeffs per term, because they multiply a whole vector of
    ciphertext components.  Count them with `lin_coeffs` so the noise
    budget covers them."""

    def __init__(self, q=256, Q=(1 << 61) - 1, n=64, depth=3,
                 sigma=None, alpha=None, lin_coeffs=None, lwe_dim=None):
        assert math.gcd(q, Q) == 1, "paper requires gcd(q, Q) = 1"
        self.q = q
        self.Q = Q
        self.n = n
        # LWE secret dimension per copy; None keeps the historical
        # shared-secret layout (one secret for all n slots).  Values
        # > 1 give every slot an independent secret (format v4).
        self.lwe_dim = n if lwe_dim is None else lwe_dim
        if self.lwe_dim < 1:
            raise ValueError("lwe_dim must be >= 1")
        self.depth = depth
        if lin_coeffs is None:
            lin_coeffs = q - 1  # default: plaintext coefficients in Z_q
        # Worst-case accumulated noise over a depth-d linear circuit:
        # depth * lwe_dim coefficient terms per input, bounded by
        # (q-1) each for Z_q plaintext coefficients or (q-1)*lin_coeffs
        # each for QRP-plaintext-ring coefficients (lin_coeffs < q),
        # times an operand noise of at most q * SUPPORT (the q factor:
        # every encode adds q*e, and a coefficient scales the ENTIRE
        # ciphertext including its noise).  The support is the SAMPLER'S
        # hard bound noise_support(sigma) = 16*sigma, not sigma itself
        # (the sample's std is sqrt(2)*sigma, so a std-based budget
        # would under-bound the worst case by the support factor).
        # The total must stay below Q/2 so that centering the decoded
        # inner value recovers the true integer and reducing it mod q
        # is exact.
        coeff_bound = (q - 1) + (q - 1) * lin_coeffs
        bound = depth * coeff_bound * self.lwe_dim
        if sigma is None:
            # choose the HARD support 16*sigma <= Q / (8 * bound * q),
            # i.e. sigma ~ Q / (128 * bound * q): a factor-8 window
            # margin against the support, so the strict assertion below
            # can never sit exactly on the boundary
            sigma = Q // (128 * bound * q)
        self.sigma = sigma
        self.alpha = sigma / Q
        # The assertion is against the sampler's HARD support
        # (noise_support(sigma) = 16*sigma), never against sigma: a
        # std-based check would be wrong in BOTH directions (the
        # support can exceed the std by the 16/sqrt(2) factor, and the
        # budget needs the support).  Window bound:
        # bound * q * 16 * sigma < Q / 4.
        assert noise_support(sigma) * bound * q < Q // 4, \
            "increase Q or reduce depth/coefficients for these params"


class LinearEvaluator:
    """Stateless PUBLIC linear evaluator over Regev encodings (spec
    Sec. 4).  Holds only the public parameters (q, Q, n) and the encoded
    columns it combines -- never a secret key, never a setup reference,
    never a closure over private data.

    eval_linear(columns, coeffs) computes Enc(sum_i c_i m_i) with public
    Z_Q coefficients c_i: the encoding's additive homomorphism applied
    slotwise, additions and scalar multiplications only (linear-only;
    never Enc * Enc)."""

    def __init__(self, params: RegevParams):
        self.p = params

    def eval_linear(self, columns, coeffs):
        p = self.p
        if len(columns) != len(coeffs):
            raise ValueError("columns and coeffs must have equal length")
        # The combination is a linear-only EVAL, not an encoding: the
        # result reuses the input columns' `a` vectors, so a proof slot
        # built this way keeps the CRS randomness of every column it
        # combines.  This is inherent to a linear-only evaluator and
        # is the reason the ZK mode's a-part solve is a DOCUMENTED
        # limitation (docs/zero_knowledge.md), not something Eval can
        # fix: re-randomizing would need the decoding key.
        acc_a = None
        acc_c1 = 0
        for col, c in zip(columns, coeffs):
            a, c1 = col
            if len(a) != p.lwe_dim:
                raise ValueError("slot vector has wrong dimension")
            if not (0 <= c < p.Q):
                raise ValueError("coefficient out of Z_Q range")
            if acc_a is None:
                acc_a = [(c * ai) % p.Q for ai in a]
            else:
                acc_a = [(x + c * y) % p.Q for x, y in zip(acc_a, a)]
            acc_c1 = (acc_c1 + c * c1) % p.Q
        return (tuple(acc_a), acc_c1)

    def eval_slotwise(self, columns, coeff_rows):
        """Per-slot public combination over n-slot encoded ring elements:
        columns[c] is the c-th slot of each column and coeff_rows[i][c]
        the plain coefficient of column i in slot c (reduced mod Q)."""
        return tuple(self.eval_linear([col[c] for col in columns],
                                      [r[c] % self.p.Q
                                       for r in coeff_rows])
                     for c in range(self.p.n))


class RegevEncoding:
    """(Gen, Esk, Dsk, Eval, in_image) for the Regev-style encoding.

    An optional `rng` can be injected for reproducible runs (tests and
    explicitly reproducible demos); the default is independent OS-backed
    randomness (encoding_regev.default_rng, a fresh secrets.SystemRandom
    draw per call) -- NOT Python's global `random` module, which other
    code may seed."""

    def __init__(self, params: RegevParams, rng=None):
        self.p = params
        self.sk = None
        self.rng = rng if rng is not None else default_rng()

    def _randrange(self, n):
        return self.rng.randrange(n)

    # -- Gen(1^kappa, Gamma) ---------------------------------------------------
    def gen(self):
        # Secret domain: s <- Z_Q^n, matching both paper editions' Sec.
        # 7.2 key generator (the original 2021 edition wrote Z_q^n; that
        # deviation is closed here).  Ring elements stay in [0, q) --
        # only the secret and the serialized enc_sk entries live in
        # [0, Q).  Format note: the verification package moved to
        # version 3 for exactly this parser-side alignment; a v2 package
        # (enc_sk in [0, q)) is not parseable by a v3 parser --
        # regenerate instead.
        # layout: lwe_dim == n -> ONE shared secret (the historical
        # layout, flat list); lwe_dim < n -> one secret per slot,
        # list-of-lists (verification format v4)
        if self.p.lwe_dim == self.p.n:
            self.sk = [self._randrange(self.p.Q)
                       for _ in range(self.p.lwe_dim)]
        else:
            self.sk = [[self._randrange(self.p.Q)
                        for _ in range(self.p.lwe_dim)]
                       for _ in range(self.p.n)]
        return ({"sk": self.sk},
                {"n": self.p.n, "lwe_dim": self.p.lwe_dim, "Q": self.p.Q})

    def _slot_sk(self, slot):
        """Secret for one slot: the flat list when the layout shares one
        secret across slots, the per-slot row otherwise."""
        sk = self.sk
        if not isinstance(sk[0], int):
            return sk[slot]
        # shared-secret layout: the secret vector must still match the
        # ciphertext's dimension (rejects stale v3-era keys mixed with
        # lwe_dim != n parameters instead of crashing in zip())
        if len(sk) != self.p.lwe_dim:
            raise ValueError("secret dimension does not match lwe_dim; "
                             "regenerate the encoding key")
        return sk

    # -- noise: chi_sigma(Z_q) ---------------------------------------------------
    def _noise(self):
        # Centered binomial stand-in for chi_sigma(Z_q): sum of two
        # scaled centered binomials.  The raw count is in [-64, 64] and
        # the SHARED support calculation (encoding_regev.noise_support)
        # turns it into the hard bound +-16*sigma for integer sigma;
        # noise_scale is only the std-matching SCALE, never the bound.
        # A signed centered sample keeps the accumulated noise
        # sum_i c_i * q * e_i bounded by the parameter budget (a
        # uniform e in [0, q) would contribute q*e ~ q^2 per term, and
        # a positive e folded mod q destroys the noise bound entirely).
        sigma = self.p.sigma
        b = NOISE_BERNOULLI
        scale = noise_scale(sigma)
        lo = sum(self._randrange(2) for _ in range(b)) - b // 2
        hi = sum(self._randrange(2) for _ in range(b)) - b // 2
        return int(round((lo + hi) * scale))

    # -- Esk(m):  C = (<a>, <a,s> + q*e + m mod Q) ------------------------------
    def encode(self, m, slot=0):
        p = self.p
        m = int(m) % p.q
        a = [self._randrange(p.Q) for _ in range(p.lwe_dim)]
        e = self._noise()
        inner = (sum(ai * si for ai, si in zip(a, self._slot_sk(0)))
                 + p.q * e + m) % p.Q
        return (tuple(a), inner)

    # -- Dsk(C):  m = (c1 - <a,s>) mod q -----------------------------------------
    def centered_inner(self, C, slot=0):
        """The CENTERED representative of c1 - <a,s> mod Q: the exact
        integer the encoding was built from, namely q*e + m with e the
        accumulated noise and m the plaintext mod q (valid as an integer
        whenever |q*e + m| < Q/2 -- the noise budget's guarantee).  The
        verifier's noise check (item 4) bounds |centered_inner| directly;
        `decode` is just this value reduced mod q."""
        p = self.p
        a, c1 = C
        inner = (c1 - sum(ai * si for ai, si in zip(a, self._slot_sk(slot)))) % p.Q
        if inner >= (p.Q + 1) // 2:
            inner -= p.Q
        return inner

    def decode(self, C, slot=0):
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
        return self.centered_inner(C, slot) % self.p.q

    # -- quadratic root detection (Def. 6) ----------------------------------------
    def decode_all(self, encs, slot=0):
        """Decode a list of encodings with the secret key; the verifier checks
        the quadratic relation on the recovered plaintexts.  `slot`
        selects the slot's secret in the per-slot layout (lwe_dim < n)."""
        return [self.decode(C, slot) for C in encs]

    # -- Eval: linear homomorphism (Def. 6) ---------------------------------------
    def eval_linear(self, encs, coeffs):
        """Enc(sum_i c_i m_i) from E(m_1),...,E(m_l) with c_i in Z_Q
        (plaintext coefficients in Z_q and application-layer scalars in
        Z_Q are both exact Z_Q multipliers of the ciphertext
        components).  Additions and scalar multiplications only -- never
        Enc * Enc."""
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
    def in_image(self, C, expected_m=None, slot=0):
        """Total decryption with sk.  If expected_m is given, also verifies
        that the encoding really is an encoding of that plaintext -- this is
        the practical image-verification oracle used by the verifier."""
        m = self.decode(C, slot)
        return expected_m is None or m == expected_m % self.p.q

    # ---------------------------------------------------------------------------
    # Extended interface used by demos/rinocchio_faithful.py.  Additive only: the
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
        if len(a) != p.lwe_dim:
            return False
        return all(isinstance(ai, int) and 0 <= ai < p.Q for ai in a) \
            and isinstance(c1, int) and 0 <= c1 < p.Q

    def encode_many(self, ms, slot=0):
        """Independent encodings [Esk(m_1), ..., Esk(m_k)] -- fresh `a` and
        fresh noise per element (as Esk does), NOT a homomorphic combination."""
        return [self.encode(m, slot) for m in ms]

    def encode_pair(self, m0, m1, slot=0):
        """Two independent encodings of the two Z_q coefficients (m0, m1) of
        one plaintext ring element (the paper's Ring-LWE-style extension:
        N = 2 copies for a rank-2 GR(2^8,2) element)."""
        return (self.encode(m0, slot), self.encode(m1, slot))

def make_encoding(params: RegevParams):
    enc = RegevEncoding(params)
    sk, pk = enc.gen()
    return enc, pk, sk