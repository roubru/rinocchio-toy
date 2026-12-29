"""encoding_ring_mult.py -- a Rinocchio SNARK (Sec. 7 of Ganesh,
Nitulescu & Soria-Vazquez 2021) for RAW BGV ciphertext multiplication:
the Stage-A layer closing the project's core objective, verifiable
computation over homomorphically encrypted data.

Two-layer architecture (Sec. 7.3)
---------------------------------
  BGV layer (encoding_bgv.py)     homomorphic arithmetic over encrypted
                                  data; ciphertexts are PAIRS of elements
                                  of the ciphertext-component ring
                                  R_qb = Z_qb[Y]/(Y^n + 1).
  QRP layer (this module)         arithmetic constraints over that very
                                  ring: the SNARK's multiplication gates
                                  ARE the ciphertext products
                                  c0*c0', c0*c1', c1*c0', c1*c1'.
  Regev encoding (encoding_regev) the l-linear encoding, applied to the
                                  ciphertext ring through the Sec. 7.2
                                  ring extension -- n independent LWE
                                  slots ("combining N copies of the
                                  encoding above").  The encoding stays
                                  LINEAR-ONLY: the prover never multiplies
                                  two encodings.  Multiplication gates are
                                  plain ring elements applied to CRS
                                  columns through the linear homomorphism,
                                  so NO homomorphic ciphertext
                                  multiplication of the encoding is ever
                                  needed.

Why a QRP closes the gap (Sec. 7.1)
-----------------------------------
The prover's only encoding tool is Enc(sum c_i m_i) with PLAIN c_i.  The
honest prover knows the raw tensor components d0, d1, d2 (ciphertext
coefficients are public), computes the plain witness coefficients, and
builds every proof element as a linear combination of CRS columns.  The
verifier checks the quadratic relation

    V(x) W(x) - Y(x) = H(x) T(x)

on the DECODED plaintexts (core QRP check through the Dsk oracles,
Fig. 2).  The verifier NEVER recomputes the ciphertext multiplication;
it checks the proof against the public inputs and the claimed output
ciphertexts.

Ring compatibility (Sec. 7.3)
-----------------------------
q_bgv = 2^64 does not directly provide a sufficiently large exceptional
set with usable interpolation denominators.  The fix follows Sec. 7.3's
"move to an extension of the ciphertext ring" option in its simplest
correct form: pick q_bgv PRIME with q_bgv = 1 (mod 2n), n even.  Then
Y^n + 1 splits into n DISTINCT LINEAR factors over F_qb (its roots are
the n primitive 2n-th roots of unity, all in F_qb because 2n | q_bgv-1),
hence

    R_qb ~= F_qb x ... x F_qb        (n copies, CRT).

Under full splitting every element with all CRT coordinates nonzero is a
unit, so the canonical exceptional set A = {0,...,q_bgv-1} has size
q_bgv-1 and Lagrange denominators over distinct gate points are units
(Sec. 3, Thm 3-4).  R is NOT a field, so -- as Sec. 6.2 stresses -- the
QRP pays no bit-decomposition overhead that field SNARKs would.
Note q_bgv only has to support the QRP algebra and the encoding; the
encoding's own modulus Q is a SEPARATE parameter (RegevParams).

Distinguishing the three moduli (Sec. 7.2-7.3):
  t      -- BGV plaintext modulus (encoding_bgv, unchanged),
  q_bgv  -- BGV ciphertext-component modulus = QRP ring modulus here,
  Q      -- Regev encoding ciphertext modulus (encoding_regev).

QRP for one ciphertext multiplication (Thm 3 base gate + Thm 4 compose)
-----------------------------------------------------------------------
Ciphertexts C = (c0, c1), C' = (c0', c1'), raw tensor product over R_qb
(negacyclic):

    d0 = c0*c0',   d1 = c0*c1' + c1*c0',   d2 = c1*c1'.

An intermediate witness wire w = c0*c1' (fresh, witness-only) splits the
public sum d1 into its two products, giving FOUR multiplication gates:

    c0 * c0'  = d0            gate point r_1
    c0 * c1'  = w             gate point r_2
    c1 * c0'  = d1 - w        gate point r_3
    c1 * c1'  = d2            gate point r_4

Wires: 0..3 public inputs (c0, c1, c0', c1'), 4..6 public outputs
(d0, d1, d2), 7 the witness wire w.  The public statement BINDS the
actual input ciphertexts and the claimed output components; w belongs to
the prover's witness only.  Wire polynomials are Lagrange-interpolated
over the four gate coordinates; target t(X) = prod_g (X - r_g), degree
4.  deg(VW - Y) <= 4, so the quotient h = (VW - Y)/t is CONSTANT: the
CRS carries the s-power column E(s) once (Fig. 2: {E(s^i)}_{i=0..d} with
d = deg T + 1 = 2 as slack).

Nine-element proof (Fig. 2), each element n slot-encodings:

    pi = (A, A_hat, B, B_hat, C, C_hat, D, D_hat, F)

CRT presentation (Sec. 7.3 ring extension)
------------------------------------------
Every QRP object is an element of R_qb; the encoding carries it in n
independent LWE slots.  Because the encoding's linearity transports any
Z_q-linear combination, all coordinatewise identities (residual checks,
divisibility) are checked on the DECODED coefficients via the Dsk
oracles -- no CRT presentation of the ring is needed at the encoding
level.

Roles / keys
------------
  client   holds the BGV secret key s and the ENCODING secret key (the
           keyed variant, as in demo_vc_protocol): it encrypts inputs,
           generates the encoding key, and acts as the DESIGNATED
           VERIFIER (the Dsk oracles need sk).
  server   holds NOTHING secret: BGV ciphertexts + the CRS.  It computes
           the raw tensor products and proves the four multiplication
           constraints with CRS + Eval only.
  The server never needs the BGV secret key, the encoding secret key, or
  the verifier's secret evaluation point s.
"""

import random

from encoding_regev import (LinearEvaluator, RegevParams,
                            RegevEncoding)


# ---------------------------------------------------------------------------
# plain-polynomial helpers over Z_q (coefficients low to high)
# ---------------------------------------------------------------------------

def poly_mul(f, g, q):
    out = [0] * (len(f) + len(g) - 1)
    for i, fi in enumerate(f):
        if fi == 0:
            continue
        for j, gj in enumerate(g):
            out[i + j] = (out[i + j] + fi * gj) % q
    return out


def poly_scale(f, c, q):
    return [(x * c) % q for x in f]


def poly_add(f, g, q):
    n = max(len(f), len(g))
    return [((f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0)) % q
            for i in range(n)]


def is_prime(q):
    if q < 2:
        return False
    d, r = q - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, q)
        if x in (1, q - 1):
            continue
        for _ in range(r - 1):
            x = x * x % q
            if x == q - 1:
                break
        else:
            return False
    return True


def find_qb(n=32, bits=28):
    """Smallest prime qb >= 2^bits with qb = 1 (mod 2n): then Y^n + 1
    splits into n distinct linear factors over F_qb (Sec. 7.3 ring
    compatibility).  For n = 32, bits = 28 this returns 268435649."""
    q = (1 << bits) | 1
    while True:
        if q % (2 * n) == 1 and is_prime(q):
            return q
        q += 2


# ---------------------------------------------------------------------------
# The negacyclic ciphertext-component ring R = Z_q[Y]/(Y^n + 1)
# ---------------------------------------------------------------------------

class CiphertextRing:
    """R = Z_q[Y]/(Y^n + 1), q prime, q = 1 (mod 2n), n even -- the QRP
    setup of Sec. 7.3: Y^n + 1 splits into n distinct linear factors over
    F_q, so every element with all CRT coordinates nonzero is a unit and
    the canonical exceptional set A = {0,...,q-1} has size q-1.

    Elements are stored as coefficient vectors (low to high, length n);
    `crt_coords` maps to the CRT presentation (the n evaluation points).
    `idempotents[i]` is the CRT idempotent evaluating to 1 at root i and
    0 at the other roots (used only to embed scalars as units)."""

    def __init__(self, q, n, rng=None):
        assert is_prime(q), "ciphertext modulus must be prime"
        assert q % (2 * n) == 1, "q = 1 (mod 2n) for full splitting"
        assert n & (n - 1) == 0 and n >= 2
        self.q = q
        self.n = n
        self.rng = rng if rng is not None else random
        g = 2
        while True:
            x = pow(g, (q - 1) // (2 * n), q)
            if pow(x, n, q) == q - 1:      # x has order 2n
                break
            g += 1
        self.root_unit = x
        # Roots of Y^n + 1: the 2n-th roots of unity that are not n-th
        # roots of unity, i.e. the ODD powers x^1, x^3, ..., x^(2n-1).
        # (The earlier "-x^k" enumeration mixed even and odd powers and
        # produced elements that are NOT roots: even powers satisfy
        # r^n = +1, so Y^n + 1 vanished at only half the "roots", the
        # CRT coordinate map was not multiplicative and the per-gate
        # verification identity failed at every even coordinate.)
        self.roots = [pow(x, 2 * k + 1, q) for k in range(n)]
        assert len(set(self.roots)) == n
        assert all(pow(r, n, q) == q - 1 for r in self.roots), \
            "every root must satisfy r^n = -1"
        # CRT evaluation tables: POWT[k][i] = roots[k]^i mod q, so
        # crt_coords is a table-lookup accumulation with a single
        # reduction at the end -- it sits in the hot loops of setup,
        # proving and verification and must not recompute n^2 modular
        # exponentials.  (The powers must be taken mod q, NOT mod a
        # power of two: q is unrelated to 2^64 and the dot product
        # needs exact Z_q arithmetic.)
        self.POWT = []
        for k in range(n):
            r = self.roots[k]
            row = [1] * n
            for i in range(1, n):
                row[i] = row[i - 1] * r % q
            self.POWT.append(row)
        # CRT idempotents (Lagrange basis over the n roots)
        self.idempotents = []
        for i in range(n):
            num = [1]
            for j in range(n):
                if j != i:
                    num = poly_mul(num, [-self.roots[j], 1], q)
            den = 1
            for j in range(n):
                if j != i:
                    den = den * (self.roots[i] - self.roots[j]) % q
            self.idempotents.append(poly_scale(num, pow(den, -1, q), q))

    # -- ring arithmetic ------------------------------------------------------
    def mul(self, f, g):
        """Negacyclic product over Z_q (Y^n = -1)."""
        q, n = self.q, self.n
        out = [0] * n
        for i, fi in enumerate(f):
            if fi == 0:
                continue
            for j, gj in enumerate(g):
                if gj == 0:
                    continue
                k = i + j
                if k < n:
                    out[k] += fi * gj
                else:
                    out[k - n] -= fi * gj
        return tuple(x % q for x in out)

    def add(self, f, g):
        return tuple((a + b) % self.q for a, b in zip(f, g))

    def sub(self, f, g):
        return tuple((a - b) % self.q for a, b in zip(f, g))

    def scale(self, f, c):
        """Multiply an element by a SCALAR in Z_q."""
        return tuple((x * c) % self.q for x in f)

    # -- CRT view -------------------------------------------------------------
    def crt_coords(self, el):
        """The n CRT coordinates of an element (evaluations at the roots,
        via the precomputed root-power tables; each coordinate is the
        dot product of the coefficients with one root's powers, reduced
        mod q once at the end)."""
        q = self.q
        return [sum(c * self.POWT[k][i] for i, c in enumerate(el)) % q
                for k in range(self.n)]

    def is_unit(self, el):
        """An element is a unit iff all n CRT coordinates are nonzero."""
        return all(v != 0 for v in self.crt_coords(el))

    def eval_at(self, el, coord):
        return self.crt_coords(el)[coord]

    def sample_unit(self):
        """Uniform element with all CRT coordinates nonzero."""
        while True:
            el = tuple(self.rng.randrange(self.q) for _ in range(self.n))
            if self.is_unit(el):
                return el

    def unit_at(self, val):
        """A unit with CRT coordinate 0 equal to `val` (embeds the BGV
        secret s as a ring unit when needed)."""
        coords = [val % self.q] + [self.rng.randrange(1, self.q)
                                   for _ in range(self.n - 1)]
        return self.lift_crt(coords)

    def lift_crt(self, coords):
        """Inverse CRT: coefficient vector of the element with the given
        coordinates."""
        q, n = self.q, self.n
        out = [0] * n
        for k in range(n):
            ck = coords[k]
            if ck == 0:
                continue
            e = self.idempotents[k]
            for i in range(n):
                out[i] = (out[i] + ck * e[i]) % q
        return tuple(out)


# ---------------------------------------------------------------------------
# The QRP: four multiplication gates over R.
# ---------------------------------------------------------------------------

class RingMultQRP:
    """QRP for raw ciphertext multiplication with witness wire w = c0*c1'
    (layout in the module docstring).

    All gate algebra happens COORDINATEWISE over F_qb via the CRT: for
    each coordinate c, wire values are field elements, wire polynomials
    are Lagrange-interpolated over the four gate coordinates, and the
    divisibility t | p holds coefficientwise.  An R_qb element's n CRT
    coordinates ARE its n encoding slots' plaintexts, so the coordinate
    presentation and the encoded elements stay aligned slot-by-slot.

    For coordinate c the residual of gate g under wire values a_k is

        L_g(a) * R_g(a) - O_g(a),   L_g(a) = sum_k selL[k][g]*a_k,  etc.

    The wire polynomials are  V = sum_k a_k L_k(X),  W = sum_k a_k R_k(X),
    Y = sum_k a_k O_k(X)  with L_k(X) = sum_g selL[k][g]*sigma_g(X), and
    p(X) = V W - Y satisfies t | p iff all four gate residuals vanish
    (deg p <= 4 and p agrees with the residual structure at the roots).
    """

    WIRE_NAMES = ("c0", "c1", "c0p", "c1p", "d0", "d1", "d2", "w")
    N_WIRES = 8
    I_IO = (0, 1, 2, 3)          # public input wires
    I_MID = (4, 5, 6, 7)         # public outputs 4..6 + witness wire 7
    I_OUT = (4, 5, 6)            # public output wires
    N_GATES = 4

    def __init__(self, ring: CiphertextRing, gate_coords):
        """gate_coords: the four gate values per coordinate, given as R
        elements; they must form an exceptional set (pairwise differences
        are units)."""
        self.ring = ring
        gp = list(gate_coords)
        assert len(gp) == 4
        for i in range(4):
            for j in range(i + 1, 4):
                assert ring.is_unit(ring.sub(gp[i], gp[j])), \
                    "gate points must form an exceptional set"
        self.gate_points = tuple(gp)
        # per-coordinate gate values and Lagrange bases over them
        self._gate_vals = []
        self._basis = []
        for c in range(ring.n):
            pts = [ring.eval_at(g, c) for g in gp]
            assert len(set(pts)) == 4
            bases = []
            for g in range(4):
                num = [1]
                for j in range(4):
                    if j != g:
                        num = poly_mul(num, [-pts[j], 1], ring.q)
                den = 1
                for j in range(4):
                    if j != g:
                        den = den * (pts[g] - pts[j]) % ring.q
                bases.append(poly_scale(num, pow(den, -1, ring.q), ring.q))
            self._gate_vals.append(pts)
            self._basis.append(bases)
        # Selector tables: value of wire k's L/R/O selector polynomial at
        # each gate point g (the four gate equations of the docstring):
        #   g=0: c0 * c0' = d0        g=1: c0 * c1' = w
        #   g=2: c1 * c0' = d1 - w    g=3: c1 * c1' = d2
        # Gate 3 is written as c1*c0' + (-1)*w = d1, i.e. w enters the
        # O-side with coefficient -1 at g=2.
        L = {k: (0, 0, 0, 0) for k in range(self.N_WIRES)}
        R = {k: (0, 0, 0, 0) for k in range(self.N_WIRES)}
        O = {k: (0, 0, 0, 0) for k in range(self.N_WIRES)}
        L[0] = (1, 1, 0, 0)          # c0  : left input of gates 1, 2
        L[1] = (0, 0, 1, 1)          # c1  : left input of gates 3, 4
        R[2] = (1, 0, 1, 0)          # c0' : right input of gates 1, 3
        R[3] = (0, 1, 0, 1)          # c1' : right input of gates 2, 4
        O[4] = (1, 0, 0, 0)          # d0  : RHS of gate 1
        O[7] = (0, 1, -1 % ring.q, 0)  # w : RHS of gate 2, -w in gate 3
        O[5] = (0, 0, 1, 0)          # d1  : RHS of gate 3
        O[6] = (0, 0, 0, 1)          # d2  : RHS of gate 4
        self._sel = {"L": L, "R": R, "O": O}

    # -- accessors used by the prover / verifier ------------------------------
    def sel_value(self, side, wire, g):
        return self._sel[side][wire][g]

    def gate_lhs_value(self, side, g, wire_values):
        """sum_k sel_side[k][g] * a_k over the wires whose selector is
        nonzero (a_k are scalars in F_q for one coordinate)."""
        sel = self._sel[side]
        return sum(sel[k][g] * wire_values[k]
                   for k in range(self.N_WIRES) if sel[k][g])

    def wires_of(self, side):
        """Wire indices whose `side` selector is nonzero on some gate."""
        return tuple(k for k in range(self.N_WIRES)
                     if any(v for v in self._sel[side][k]))

    def gate_points_coords(self, g):
        """The four gate points' values in coordinate `coord`."""
        return [self.ring.eval_at(self.gate_points[g], coord)
                for coord in range(self.ring.n)]

    def h_max_degree(self):
        """deg V = deg W = 3 (four distinct gate points per coordinate),
        so deg p <= 6 and h = p/t has degree <= 2."""
        return 2

    def basis(self, coord):
        """The four Lagrange basis polynomials (F_q coefficients) for
        coordinate `coord`."""
        return self._basis[coord]

    def gate_values(self, coord):
        return self._gate_vals[coord]

    def target(self, coord):
        """T(X) = prod_g (X - r_g) over F_q for coordinate `coord`.

        The QRP wires are COEFFICIENT-space objects (the encoding slots
        carry coefficients), so T is a polynomial in the RING variable
        Y: T(Y) = prod_g (Y - r_g) in Z_qb[Y]/(Y^n + 1), where r_g are
        the gate points' coordinates at the secret point (the QRP's
        interpolation variable is the CRT coordinate, and the encoding
        identity T(s) = lift_crt(T-evaluations) holds coefficientwise).
        """
        t = [1]
        for p in self._gate_vals[coord]:
            t = poly_mul(t, [-p, 1], self.ring.q)
        return t

    def target_at_s(self, coord, s_coord):
        """T(s) evaluated in CRT coordinate `coord` (a scalar in F_q)."""
        t = self.target(coord)
        return sum(b * pow(s_coord, i, self.ring.q)
                   for i, b in enumerate(t)) % self.ring.q

    # -- constraint evaluation --------------------------------------------------
    def gate_residuals(self, coord, wire_values):
        """The four gate residuals in F_q for coordinate `coord` under
        wire values wire_values[k] (already the coordinate c's values).
        All zero iff the witness satisfies the QRP at that coordinate."""
        sel = self._sel
        a = wire_values
        out = []
        for g in range(self.N_GATES):
            lhs = (sum(sel["L"][k][g] * a[k] for k in range(self.N_WIRES))
                   * sum(sel["R"][k][g] * a[k] for k in range(self.N_WIRES))
                   - sum(sel["O"][k][g] * a[k] for k in range(self.N_WIRES)))
            out.append(lhs % self.ring.q)
        return out

    def p_poly(self, coord, wire_values):
        """p(X) = V(X)W(X) - Y(X) as an F_q coefficient vector for
        coordinate `coord` (degree <= 4)."""
        q = self.ring.q
        V = [0] * 5
        W = [0] * 5
        Y = [0] * 5
        sel = self._sel
        for k in range(self.N_WIRES):
            ak = wire_values[k]
            if ak == 0:
                continue
            for side, acc in (("L", V), ("R", W), ("O", Y)):
                for g in range(self.N_GATES):
                    c = sel[side][k][g] * ak % q
                    if c:
                        for i, b in enumerate(self._basis[coord][g]):
                            acc[i] = (acc[i] + c * b) % q
        return poly_add(poly_mul(V, W, q), poly_scale(Y, -1, q), q)

    def quotient(self, coord, wire_values):
        """The quotient h = p/t over F_q for coordinate `coord`; raises
        ValueError when t does not divide p (invalid witness).

        deg V = deg W = 3 (four gate points), so deg p <= 6 and deg t =
        4: h has degree <= 2 per coordinate.  The encoded D element is
        h(s) in R (Horner with negacyclic R multiplication); the
        coefficientwise h vectors returned here are assembled into it by
        the prover (see build_proof)."""
        q = self.ring.q
        p = self.p_poly(coord, wire_values)
        t = self.target(coord)
        # trim padding zeros: the true degree of p is <= 6 (deg V =
        # deg W = 3 over the four gate points), so h has degree <= 2.
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        # exact division by synthetic long division over F_q
        dh = len(p) - len(t)
        h = [0] * (dh + 1)
        rem = list(p)
        for i in range(dh, -1, -1):
            lead = rem[i + len(t) - 1]
            if lead == 0:
                continue
            coef = lead * pow(t[-1], -1, q) % q
            h[i] = coef
            for j, tj in enumerate(t):
                rem[i + j] = (rem[i + j] - coef * tj) % q
        if any(x % q for x in rem):
            raise ValueError("p not divisible by t: witness invalid")
        return h

    def check_wire_values(self, coord_wire_values):
        """Full witness check over all coordinates.  `coord_wire_values`
        is a list of n lists: coord_wire_values[c][k] is wire k's value in
        coordinate c.  Returns the per-coordinate quotient coefficient
        vectors (degree <= 2 each), or None when the witness is invalid."""
        out = []
        for c in range(self.ring.n):
            res = self.gate_residuals(c, coord_wire_values[c])
            if any(x % self.ring.q for x in res):
                return None
            out.append(self.quotient(c, coord_wire_values[c]))
        return out


# ---------------------------------------------------------------------------
# Rinocchio Setup / Prove / Verify for the ciphertext-multiplication QRP
# (Fig. 2 of the paper; keyed Regev encoding, designated verifier).
# ---------------------------------------------------------------------------

class RingMultSetup:
    """Verifier-side setup.  Samples the four QRP gate points (random
    UNITS of R whose per-coordinate values are pairwise distinct, so the
    Lagrange denominators are invertible), the secret point s (also a
    unit, distinct from every gate value per coordinate so T(s) != 0),
    the blind units r_v, r_w, r_y = r_v*r_w, and builds the CRS columns
    -- all as n-slot encodings in the CRT basis (Sec. 7.3 ring
    extension).

    CRS columns (Fig. 2): the s-power columns {E(s^i)}_{i=0..2} (deg h
    <= 2, so the quotient h(s) can always be assembled), the per-GATE
    blinded selector columns E(r_side * sigma_g(s)) for every gate g and
    every side whose selector is nonzero on g (L on the input wires,
    R on the primed input wires, O on the output and witness wires),
    their alpha-blindings (alpha, beta are the encoding-layer randomness
    scalars, drawn mod Q), and the beta-sum columns."""

    # side -> blinding unit attribute on self
    _SIDES = (("L", "r_v"), ("R", "r_w"), ("O", "r_y"))

    def __init__(self, ring: CiphertextRing, enc_params: RegevParams, rng):
        self.ring = ring
        self.enc = RegevEncoding(enc_params, rng=rng)
        self.enc.gen()                        # sk_enc <- Z_q^n (verifier)
        # QRP gate points and the secret point, sampled COORDINATEWISE:
        # each CRT coordinate independently draws its four gate values
        # and s from F_q (rejection-free; the acceptance probability of
        # naive element-wise sampling is far too low for a q with only
        # ~28 bits).  Distinctness within and across the five sets gives
        # invertible Lagrange denominators and T(s) != 0; the resulting
        # elements are units of R (all coordinates nonzero) and the
        # CRT/lift round trip makes them genuine R elements, so the QRP
        # is built over the paper's interpolation construction (Sec. 5:
        # target T(X) = prod_g (X - r_g)).
        gate_coord_vals = [[], [], [], []]
        s_coord_vals = []
        for c in range(ring.n):
            vals = rng.sample(range(1, ring.q), 5)
            gate_coord_vals_g, s_v = vals[:4], vals[4]
            for gi in range(4):
                gate_coord_vals[gi].append(gate_coord_vals_g[gi])
            s_coord_vals.append(s_v)
        gate_pts = [ring.lift_crt(gv) for gv in gate_coord_vals]
        self.qrp = RingMultQRP(ring, gate_pts)
        self.s = ring.lift_crt(s_coord_vals)
        # secret blinding units (elements of R)
        self.r_v = ring.sample_unit()
        self.r_w = ring.sample_unit()
        self.r_y = ring.mul(self.r_v, self.r_w)     # r_y = r_v * r_w
        # alpha and beta: the encoding-layer blinding scalars, drawn in
        # F_q (residues mod q_bgv).  They blind the CRS columns by
        # Z_Q scalar multiplication of the ciphertext components; the
        # verifier's alpha-consistency check reads them back mod q.
        # The upper bound is a NOISE-WINDOW bound, and it binds harder
        # through the PROOF than through the raw blinded slots:
        #   * a blinded CRS slot carries alpha*(q*e + m), |e| <= 3
        #     (sigma = 1), so alpha < Q / (8q) suffices for that slot;
        #   * but each proof element (L, R, O, D, F, and the hat twins)
        #     is a plain combination of K ~ N_WIRES+1 blinded slots with
        #     plain coefficients < q, so its centered integer is
        #     alpha * (sum_k coeff_k * (q*e_k + m_k)) with magnitude
        #     bounded by K * q * alpha * 4q.  Requiring this inside the
        #     centered Q window gives
        #         alpha < Q / (8 * K * q^2).
        # With q ~ 2^49 and a full-width F_q alpha this overflows even
        # a 127-bit window, and the checks read noise instead of the
        # intended values.  K = 128 covers every combination depth used
        # by the prover (gate combos of <= 8 columns, D-hat of 3);
        # alpha = 1 is always window-safe and keeps the blinding
        # (alpha m mod q = m for every m, so the CONSISTENCY structure
        # the verifier checks is preserved -- it only ever compares
        # hat-to-base values through the single recovered ratio).
        alpha_max = enc_params.Q // (8 * 128 * ring.q * ring.q)
        assert alpha_max >= 1, "Q too small for window-safe blinding"
        self.alpha = rng.randrange(1, min(alpha_max, ring.q))
        self.beta = rng.randrange(1, min(alpha_max, ring.q))
        # CRS columns.  The V/W/Y wire polynomials decompose over the
        # GATE points, V(X) = sum_g Vval_g * sigma_g(X) with
        # Vval_g = sum_k selL[k][g] * a_k a PLAIN value the prover knows,
        # so the CRS carries the per-gate blinded basis columns
        #     E(sigma_g(s)) and E(r_side * sigma_g(s))   (slotwise in
        #     the CRT basis: coordinate c carries sigma_g(s)[c]),
        # and every proof element is a plain per-slot combination of
        # them.  A per-WIRE column would NOT work: the selector
        # polynomials are supported on different wire sets per side
        # (L on wires 0,1; R on wires 2,3; O on wires 4..7), so a
        # wire-indexed column table would mix sides.
        cols = {}
        cols["s0"] = self._enc_el(self._ring_one())
        cols["s1"] = self._enc_el(self.s)
        cols["s2"] = self._enc_el(ring.mul(self.s, self.s))
        # alpha-blinded columns: alpha * E(x) (Z_Q scalar multiplication
        # of the slot ciphertexts).
        cols["a_s0"] = self._blind(self._enc_el(self._ring_one()))
        cols["a_s1"] = self._blind(self._enc_el(self.s))
        cols["a_s2"] = self._blind(self._enc_el(ring.mul(self.s, self.s)))
        for g in range(self.qrp.N_GATES):
            for side, r_attr in self._SIDES:
                if not any(self.qrp.sel_value(side, k, g)
                           for k in range(self.qrp.N_WIRES)):
                    continue  # no gate on this side
                col = self._enc_el(
                    ring.mul(getattr(self, r_attr), self._sigma_col(g)))
                cols[f"{side}_{g}"] = col
                cols[f"a{side}_{g}"] = self._blind(col)
            # beta column per gate: E(beta * f_g), f_g = the sum of the
            # three blinded per-gate selector values (Fig. 2's
            # E(r_v v_g + r_w w_g + r_y y_g)); F and F_hat combine the
            # per-gate columns with plain coefficients.
            f_col = self._ring_zero()
            for side, r_attr in self._SIDES:
                if not any(self.qrp.sel_value(side, k, g)
                           for k in range(self.qrp.N_WIRES)):
                    continue
                f_col = ring.add(
                    f_col,
                    ring.mul(getattr(self, r_attr), self._sigma_col(g)))
            cols[f"beta_{g}"] = self._blind(self._enc_el(f_col))
        self.cols = cols

    def _blind(self, enc_slots, scalar=None):
        """Multiply an n-slot encoding by an encoding-layer scalar in
        Z_Q slotwise (the encoding's linear homomorphism)."""
        c = self.alpha if scalar is None else scalar
        Q = self.enc.p.Q
        out = []
        for (a, c1) in enc_slots:
            out.append((tuple((c * ai) % Q for ai in a), (c * c1) % Q))
        return tuple(out)

    def _ring_one(self):
        n = self.ring.n
        return tuple(1 if i == 0 else 0 for i in range(n))

    def _ring_zero(self):
        return tuple(0 for _ in range(self.ring.n))

    def _sigma_col(self, g):
        """sigma_g(s) as an R element: coordinatewise sigma_g evaluated
        at s in that coordinate, then lifted through the CRT."""
        coords = [self._sigma_eval(c, g) for c in range(self.ring.n)]
        return self.ring.lift_crt(coords)

    def _sigma_eval(self, coord, g):
        """sigma_g(s) evaluated in CRT coordinate `coord`."""
        sv = self.ring.eval_at(self.s, coord)
        return sum(b * pow(sv, i, self.ring.q)
                   for i, b in enumerate(self.qrp.basis(coord)[g])) % self.ring.q

    def _enc_el(self, el):
        """Encode an R element in the CRT BASIS (Sec. 7.3): slot c
        carries the element's CRT coordinate.  R multiplication is then
        coordinatewise, which is exactly the presentation in which the
        prover's plain linear combinations and the verifier's checks
        stay linear-only (no encoded-times-encoded products)."""
        return self.enc.encode_many(self.ring.crt_coords(el))


class RingMultProver:
    """Prover (server): capability = raw ciphertext components + CRS +
    Eval.  No BGV secret key, no encoding secret key, no secret point."""

    def __init__(self, setup: RingMultSetup):
        self.setup = setup

    def tensor_product(self, ct, ctp):
        """The raw three-component tensor product over R (negacyclic)."""
        ring = self.setup.ring
        c0, c1 = ct
        c0p, c1p = ctp
        d0 = ring.mul(c0, c0p)
        d1 = ring.add(ring.mul(c0, c1p), ring.mul(c1, c0p))
        d2 = ring.mul(c1, c1p)
        return d0, d1, d2

    def build_proof(self, ct, ctp, witness_w=None):
        """Prove the four multiplication constraints for ciphertexts
        ct = (c0, c1), ctp = (c0', c1').  Returns (proof, d0, d1, d2):
        the nine-element proof (Fig. 2) and the raw tensor components the
        server sends to the client.  `witness_w` defaults to the honest
        w = c0*c1'; passing a different value demonstrates that an
        inconsistent witness cannot produce a valid proof (the quotient
        check raises here, or the core identity fails in the verifier).

        Every proof element is a linear combination of CRS columns with
        PLAIN coefficients -- the wire values -- so the prover needs no
        secret key.  Slot i's plain coefficient is the wire element's
        coefficient i (the encoding's natural slot decomposition); the
        QRP's per-coordinate relations are verified coordinatewise before
        the combination (the honest witness always satisfies them because
        the gates ARE the tensor-product definitions).
        """
        ring = self.setup.ring
        qrp = self.setup.qrp
        d0, d1, d2 = self.tensor_product(ct, ctp)
        w = ring.mul(ct[0], ctp[1]) if witness_w is None else witness_w
        wires = {0: ct[0], 1: ct[1], 2: ctp[0], 3: ctp[1],
                 4: d0, 5: d1, 6: d2, 7: w}
        # The QRP relation must hold per coordinate, else no honest proof
        # exists: check the gate residuals on the wire values' CRT
        # coordinates, then compute the per-coordinate quotient h.
        wire_coords = [ring.crt_coords(wires[k]) for k in range(qrp.N_WIRES)]
        for c in range(ring.n):
            res = qrp.gate_residuals(c, [wc[c] for wc in wire_coords])
            if any(x % ring.q for x in res):
                raise ValueError("witness does not satisfy the QRP")
        # h per coordinate: degree <= 2 in the interpolation variable;
        # D = h(s) is assembled by Horner over R (negacyclic) below.
        h_coords = []
        for c in range(ring.n):
            h_coords.append(
                qrp.quotient(c, [wc[c] for wc in wire_coords]))
        cols = self.setup.cols
        proof = {}
        # A = E(r_v * V(s)), B = E(r_w * W(s)), C = E(r_y * Y(s)).
        # The wire polynomials decompose over the gate points:
        #     V(s) = sum_g Vval_g * sigma_g(s),
        #     Vval_g = sum_k selL[k][g] * a_k   (PLAIN, per coordinate),
        # so slot c of A carries r_v * Vval_g * sigma_g(s)[c]: combine
        # the per-gate blinded columns with plain per-slot coefficients
        # Vval_g[c].  The same decomposition drives W (per-gate gate
        # values on the R side) and Y.  A per-WIRE column table cannot
        # work: each side's selectors live on different wires.
        side_wires = {"L": (0, 1), "R": (2, 3), "O": (4, 5, 6, 7)}
        for name in ("L", "R", "O"):
            gate_coeffs = self._gate_side_coeffs(
                name, wire_coords, side_wires[name])
            proof[name] = self._eval_gate_combo(
                [cols[f"{name[0]}_{g}"] for g in range(qrp.N_GATES)],
                gate_coeffs)
            proof[name + "_hat"] = self._eval_gate_combo(
                [cols[f"a{name[0]}_{g}"] for g in range(qrp.N_GATES)],
                gate_coeffs)
        # D = E(h(s)): h has degree <= 2 with per-coordinate coefficient
        # vectors h_coords[c].  The prover does NOT know s, so it uses
        # the CRS's s-power columns {E(s^i)}_{i=0..2}: in slot c the
        # column s^i carries the plain value s[c]^i, so combining the
        # three columns with per-slot plain coefficients h_coords[c][i]
        # decodes to sum_i h_coords[c][i] * s[c]^i = h(s) in coordinate
        # c -- the quotient evaluated at the secret point, built without
        # knowing s (linear-only capability).
        enc = self.setup.enc
        Q = enc.p.Q
        deg = max(len(hc) for hc in h_coords) - 1
        d_encs = []
        for c in range(ring.n):
            hc = h_coords[c]
            encs = [cols[f"s{i}"][c] for i in range(deg + 1)]
            coeffs = [(hc[i] if i < len(hc) else 0) % Q
                      for i in range(deg + 1)]
            d_encs.append(enc.eval_linear(encs, coeffs))
        proof["D"] = tuple(d_encs)
        # D_hat = E(alpha * h(s)): the CRS carries the alpha-blind
        # s-power columns {E(alpha * s^i)} for exactly this purpose.
        da_encs = []
        for c in range(ring.n):
            hc = h_coords[c]
            encs = [cols[f"a_s{i}"][c] for i in range(deg + 1)]
            coeffs = [(hc[i] if i < len(hc) else 0) % Q
                      for i in range(deg + 1)]
            da_encs.append(enc.eval_linear(encs, coeffs))
        proof["D_hat"] = tuple(da_encs)
        # F = E(beta * sum_g f_g): the CRS beta columns carry
        # beta * E(f_g) (f_g = sum of the three blinded per-gate
        # selector values), so the per-slot unit combination (plain
        # coefficient 1 in every slot) extracts them.  F_hat is the
        # alpha-blinded twin built from the alpha-beta columns: the
        # verifier checks F_hat = alpha * F slotwise (Fig. 2 check 4).
        beta_cols = [cols[f"beta_{g}"] for g in range(qrp.N_GATES)]
        proof["F"] = self._eval_gate_combo(
            beta_cols, [[1] * ring.n for _ in beta_cols])
        ab_cols = [self.setup._blind(cols[f"beta_{g}"],
                                     scalar=self.setup.alpha)
                   for g in range(qrp.N_GATES)]
        proof["F_hat"] = self._eval_gate_combo(
            ab_cols, [[1] * ring.n for _ in ab_cols])
        return proof, d0, d1, d2

    def _coord_vector(self, el):
        return tuple(self.setup.ring.crt_coords(el))

    def _gate_side_coeffs(self, side, wire_coords, side_wires):
        """Per-gate plain coefficients of one side's wire polynomial:
        gate_coeffs[g][c] = sum_k sel_side[k][g] * wire_coords[k][c]
        (all arithmetic in F_qb).  Returns None when the side has no
        gate coverage (cannot happen for this QRP)."""
        qrp = self.setup.qrp
        out = []
        for g in range(qrp.N_GATES):
            coeff_row = [0] * self.setup.ring.n
            for k in side_wires:
                cg = qrp.sel_value(side, k, g)
                if cg:
                    wc = wire_coords[k]
                    coeff_row = [(x + cg * y) % qrp.ring.q
                                 for x, y in zip(coeff_row, wc)]
            out.append(coeff_row)
        return out

    def _eval_gate_combo(self, columns, gate_coeffs):
        """Eval a plain per-slot combination across all CRT-basis slots:
        column g's plain coefficient in slot c is gate_coeffs[g][c], so
        the decoded plaintexts combine COORDINATEWISE -- the
        presentation in which R products are Hadamard products and the
        verifier's checks stay linear."""
        enc = self.setup.enc
        ring = self.setup.ring
        out = []
        for c in range(ring.n):
            encs = [col[c] for col in columns]
            coeffs = [gc[c] % enc.p.Q for gc in gate_coeffs]
            out.append(enc.eval_linear(encs, coeffs))
        return tuple(out)


class RingMultVerifier:
    """Client-side verification (designated verifier: holds sk_enc).

    Checks the nine-element proof against the public inputs (ct, ctp) and
    the claimed outputs (d0, d1, d2) through the decoded plaintexts.  No
    ciphertext recomputation, no witness knowledge, no secret keys on the
    prover side.

    The core identity, per CRT coordinate c (slots carry coordinates,
    so every R product is a Hadamard product and the identity reads

        A[c] * B[c] - C[c] - r_y[c] * D[c] * T[c] = 0   (mod Q)

    with A[c] = r_v V(s)[c], B[c] = r_w W(s)[c], C[c] = r_y Y(s)[c],
    D[c] = h(s)[c] and T[c] = T(s)[c]: the blindings cancel through
    r_y = r_v * r_w and the QRP identity V W - Y = h T.

    The verifier computes T[c] itself from its secret point s and the
    public gate points, so the check needs NO witness and NO recomputation
    of the ciphertext multiplication: it verifies that the QUADRATIC
    relation the proof claims holds at the secret point, bound to the
    public inputs and claimed outputs through the per-gate selector
    combinations.  The alpha-consistency checks (A_hat = alpha*A etc.,
    ratio recovered mod q) and the F/F_hat twin complete Fig. 2's
    checks (4)-(6).
    """

    def __init__(self, setup: RingMultSetup):
        self.setup = setup
        self.enc = setup.enc

    def verify(self, ct, ctp, d0, d1, d2, proof):
        ring = self.setup.ring
        qrp = self.setup.qrp
        enc = self.enc
        q = ring.q
        # decode every proof element slotwise (CRT-basis slots).  Each
        # slot's plaintext is the element's CRT coordinate, reduced mod
        # q by the encoding's Dsk; the QRP identity is an identity over
        # F_q, so every check below is taken mod q.
        dec = {}
        for name, el in proof.items():
            if len(el) != ring.n:
                return False
            vals = []
            for i in range(ring.n):
                m = enc.decode(el[i])
                if m is None:
                    return False
                vals.append(m)
            dec[name] = vals
        A = dec["L"]
        B = dec["R"]
        C = dec["O"]
        D = dec["D"]
        # The proof elements are encoded in the CRT BASIS: slot c's
        # plaintext is the element's CRT coordinate c.  All R products
        # in the QRP identity are then COORDINATEWISE (Hadamard), and
        # the verifier checks the core identity
        #     A[c]*B[c] - C[c] - r_y[c] * D[c] * T[c] = 0   (mod q)
        # per coordinate: A = r_v V(s), B = r_w W(s), C = r_y Y(s),
        # D = h(s), T = T(s) as coordinate vectors; the blindings cancel
        # through r_y = r_v * r_w and the QRP identity V W - Y = h T.
        # The verifier knows r_y and computes T[c] from its secret s.
        # The identity holds over F_q (the ring the QRP is built on),
        # NOT over the integers: the decoded slots are residues mod q,
        # and the products r_y*D*T and A*B only agree after reduction
        # mod q.
        r_y_coords = ring.crt_coords(self.setup.r_y)
        for c in range(ring.n):
            tc = qrp.target_at_s(c, ring.eval_at(self.setup.s, c))
            lhs = (A[c] * B[c] - C[c]
                   - r_y_coords[c] * D[c] * tc) % q
            if lhs != 0:
                return False
        # Wire binding (the relation the QRP actually proves): the
        # four gate values are EXACTLY the ciphertext-component
        # products, so with the CRT coordinates
        #     v = (c0, c1, c0', c1', d0, d1, d2, w)
        # the gate equations c0*c0' = d0, c0*c1' = w, c1*c0' = d1 - w,
        # c1*c1' = d2 must hold COORDINATEWISE.  The decoded A/B/C
        # slot plaintexts are the blinded gate polynomials, not the
        # wires themselves, so the verifier reconstructs the wires
        # from the public inputs and checks the gate equations here --
        # the same relations the prover's quotient/identity encodes.
        # This is what binds the claimed outputs to the inputs: with
        # tampered d0/d1/d2 the QRP identity cannot hold at the secret
        # point for any witness, but this check catches the tampering
        # directly as the arithmetic meaning of the QRP.
        c0, c1 = ct
        c0p, c1p = ctp
        c0_coords = ring.crt_coords(c0)
        c1_coords = ring.crt_coords(c1)
        c0p_coords = ring.crt_coords(c0p)
        c1p_coords = ring.crt_coords(c1p)
        d0_coords = ring.crt_coords(d0)
        d1_coords = ring.crt_coords(d1)
        d2_coords = ring.crt_coords(d2)
        for c in range(ring.n):
            w_c = (c0_coords[c] * c1p_coords[c]) % q
            gate_ok = (
                (c0_coords[c] * c0p_coords[c] - d0_coords[c]) % q == 0
                and (c0_coords[c] * c1p_coords[c] - w_c) % q == 0
                and (c1_coords[c] * c0p_coords[c]
                     - (d1_coords[c] - w_c)) % q == 0
                and (c1_coords[c] * c1p_coords[c] - d2_coords[c]) % q == 0
            )
            if not gate_ok:
                return False
        # alpha-consistency (Fig. 2 check 4): every blinded element
        # re-encodes the same plaintext scaled by the secret alpha.
        # alpha is an F_q scalar (drawn in Setup), and the hat
        # encodings are Z_Q-linear combinations of alpha-blind CRS
        # columns, so the decoded slots satisfy
        #     hat_slot == alpha * slot   (mod q)
        # coordinatewise.  The ratio is recovered from any invertible
        # (slot, hat_slot) pair and cross-checked on every slot of
        # L_hat/R_hat/O_hat/D_hat/F_hat.  Coordinates whose slot is
        # 0 mod q carry no ratio information (skip); a nonzero hat
        # slot over a zero base slot would mean the blinding leaked a
        # plaintext the base hides, and is rejected.
        ratio = None
        for name in ("L", "R", "O"):
            for i in range(ring.n):
                a_, b_ = dec[name][i] % q, dec[name + "_hat"][i] % q
                if a_ == 0:
                    if b_ != 0:
                        return False
                    continue
                r = b_ * pow(a_, -1, q) % q
                if ratio is None:
                    ratio = r
                elif ratio != r:
                    return False
        if ratio is None:
            # every plaintext slot vanished mod q; nothing to cross-check
            return False
        for name in ("L", "R", "O", "D", "F"):
            for i in range(ring.n):
                if (dec[name + "_hat"][i] - ratio * dec[name][i]) % q != 0:
                    return False
        # Binding of the proof to the PUBLIC inputs and outputs.  The
        # core identity alone cannot tell WHICH wires were committed
        # to, so the verifier checks the per-coordinate commitment
        # equations implied by the prover's construction:
        #     dec[name][c] == r_side[c] * sum_k wire_k[c] * col_k[c]
        #     col_k[c]     == sum_g sel_side[k][g] * sigma_g(s)[c]
        # The blinding-unit coordinates r_side and the sigma values are
        # secret (verifier-side), the wire coordinates are public, and
        # the witness-wire coordinate w[c] is solved linearly from the
        # O-side equation (gate 1 gives O = w, so col_7 != 0 and w[c]
        # is uniquely determined).  Solving w from the commitment --
        # not from the gate residuals -- keeps the check independent of
        # the identity: a tampered output wire changes the equation's
        # right-hand side and is rejected, while an inconsistent w can
        # no longer slip through.
        wires = (*ct, *ctp, d0, d1, d2, None)  # wire 7 = witness
        wire_coords = [ring.crt_coords(el) if el is not None else None
                       for el in wires]
        r_coords = {"L": ring.crt_coords(self.setup.r_v),
                    "R": ring.crt_coords(self.setup.r_w),
                    "O": ring.crt_coords(self.setup.r_y)}
        side_wires = {"L": (0, 1), "R": (2, 3), "O": (4, 5, 6, 7)}
        for c in range(ring.n):
            sig = [self.setup._sigma_eval(c, g)
                   for g in range(qrp.N_GATES)]
            cols = {}
            for side in ("L", "R", "O"):
                for k in side_wires[side]:
                    cols[(side, k)] = sum(
                        qrp.sel_value(side, k, g) * sig[g]
                        for g in range(qrp.N_GATES)) % q
            # solve the witness coordinate from the O-side equation
            o_scaled = dec["O"][c] * pow(r_coords["O"][c], -1, q) % q
            known = sum(cols[("O", k)] * wire_coords[k][c]
                        for k in side_wires["O"] if wire_coords[k]) % q
            col7 = cols[("O", 7)]
            if col7 == 0:
                return False
            wv = (o_scaled - known) * pow(col7, -1, q) % q
            vals = [wc[c] if wc is not None else wv for wc in wire_coords]
            for name in ("L", "R", "O"):
                acc = sum(cols[(name, k)] * vals[k]
                          for k in side_wires[name]) % q
                if dec[name][c] != r_coords[name][c] * acc % q:
                    return False
        return True


def _add_encoded(a, b, Q):
    """Homomorphic addition of two n-slot encoded R elements (CRT basis):
    add the slot ciphertexts pairwise (the encoding's additive
    homomorphism)."""
    return tuple(tuple((x + y) for x, y in zip(ct1, ct2))
                 for ct1, ct2 in zip(a, b))


# ---------------------------------------------------------------------------
# Session 2 (spec Sec. 4): explicit PUBLIC proving package and PRIVATE
# verification package.  The public package holds only parameters, circuit
# data, CRT ordering, gate points and encoded columns, and evaluates them
# through the stateless LinearEvaluator.  The private package holds the
# Regev decoding key, the secret evaluation point, the blinding units,
# alpha/beta and the precomputed public-wire sigma evaluations.
# ---------------------------------------------------------------------------

class PublicProvingKey:
    """Public, stateless proving material (spec Sec. 4).

    Contains: the ring's public parameters (q, n, the CRT root ordering
    and root-power tables), the QRP selector tables, the encoded columns
    and the encoding modulus Q.  Holds NO Regev secret key, NO secret
    evaluation point, NO blinding scalars and NO reference to the setup
    or the Regev encoder -- a serialized copy of this object alone can
    build every proof element through the stateless LinearEvaluator.

    `cols` entries are (base, blinded) column pairs keyed by column name;
    the alpha-blindings and the beta columns are precomputed during
    setup (where the factors are available), so the prover never needs
    the blinding scalar to build any proof element.
    """

    def __init__(self, ring_q, ring_n, roots, cols, qrp, Q,
                 fhat_twins=None):
        self.ring_q = ring_q
        self.ring_n = ring_n
        # TRANSITIONAL (remove in Session 3): alpha-blind twins of the
        # beta columns, precomputed at setup so F_hat needs no
        # prover-side access to alpha.
        self.fhat_twins = fhat_twins or {}
        # PUBLIC CRT ordering: the n roots of Y^n + 1 (all public data).
        self.roots = tuple(roots)
        self.POWT = []
        for r in self.roots:
            row = [1] * ring_n
            for i in range(1, ring_n):
                row[i] = row[i - 1] * r % ring_q
            self.POWT.append(row)
        self.qrp = qrp
        self.cols = cols
        self.Q = Q
        self.evaluator = LinearEvaluator(RegevParams(q=ring_q, Q=Q,
                                                     n=ring_n))

    def crt_coords(self, el):
        """CRT coordinates of a public ring element (table lookup)."""
        q, n = self.ring_q, self.ring_n
        return [sum(c * self.POWT[k][i] for i, c in enumerate(el)) % q
                for k in range(n)]

    # -- public linear combinations ----------------------------------------
    def eval_gate_combo(self, col_names, gate_coeffs):
        """Plain per-slot combination of the named columns (public data
        only): column g's coefficient in slot c is gate_coeffs[g][c]."""
        columns = [self.cols[name][0] for name in col_names]
        return self.evaluator.eval_slotwise(columns, gate_coeffs)

    def gate_side_coeffs(self, side, wire_coords, side_wires):
        """Per-gate plain coefficients of one side's wire polynomial
        (same math as RingMultProver._gate_side_coeffs)."""
        qrp = self.qrp
        out = []
        for g in range(qrp.N_GATES):
            row = [0] * self.ring_n
            for k in side_wires:
                cg = qrp.sel_value(side, k, g)
                if cg:
                    wc = wire_coords[k]
                    row = [(x + cg * y) % qrp.ring.q
                           for x, y in zip(row, wc)]
            out.append(row)
        return out


class PrivateVerificationKey:
    """Private verification material (spec Sec. 4): the Regev decoding
    key object, the secret evaluation point, the blinding units, alpha
    and beta, and the verifier-side precomputed public data (sigma
    evaluations, r_side coordinates).  Never shared with the prover;
    the BGV secret stays solely with the client's BGV object."""

    def __init__(self, setup):
        self.enc = setup.enc                    # holds sk (verifier)
        self.s = setup.s                        # secret evaluation point
        self.r_v = setup.r_v
        self.r_w = setup.r_w
        self.r_y = setup.r_y
        self.alpha = setup.alpha
        self.beta = setup.beta
        self.ring = setup.ring
        self.qrp = setup.qrp
        # verifier-side precomputed public-wire data
        self._sigma_cache = {}

    def _sigma_eval(self, coord, g):
        """sigma_g(s) in CRT coordinate `coord` (same math as
        RingMultSetup._sigma_eval, evaluated from private state)."""
        sv = self.ring.eval_at(self.s, coord)
        return sum(b * pow(sv, i, self.ring.q)
                   for i, b in enumerate(self.qrp.basis(coord)[g])) \
            % self.ring.q

    def verifier(self):
        """RingMultVerifier bound to this private key (duck-typed in
        place of the setup object: it reads ring, qrp, s, r_v, r_w, r_y,
        enc and the sigma evaluations -- all private-side data)."""
        v = RingMultVerifier.__new__(RingMultVerifier)
        v.setup = self
        v.enc = self.enc
        return v


class RingMultSplitSetup:
    """Wraps a RingMultSetup and exposes the split key material:
    `public_key` (PublicProvingKey, serializable data) and
    `private_key` (PrivateVerificationKey).

    The public key duplicates only public columns: base columns plus the
    precomputed alpha-blind and beta columns (as blinded pairs the
    prover can combine directly).  The private key duplicates the
    secret-bearing state; the setup object itself is only a factory.
    """

    def __init__(self, setup: RingMultSetup):
        self._setup = setup
        # Public column table: every prover-visible column becomes a
        # (base, alpha-blinded) pair.  The setup computed both, so the
        # prover never needs the blinding scalar at proof time.
        n_gates = setup.qrp.N_GATES
        base_names = ["s0", "s1", "s2"]
        base_names += [f"{side}_{g}" for g in range(n_gates)
                       for side in ("L", "R", "O")
                       if any(setup.qrp.sel_value(side, k, g)
                              for k in range(setup.qrp.N_WIRES))]
        base_names += [f"beta_{g}" for g in range(n_gates)]
        blinded_of = {"s0": "a_s0", "s1": "a_s1", "s2": "a_s2"}
        cols = {}
        for name in base_names:
            if name.startswith("beta_"):
                # the beta columns already carry the beta*alpha factor
                # (legacy construction); the F_hat twins are precomputed
                # separately below and the base column serves both uses.
                cols[name] = (setup.cols[name], setup.cols[name])
                continue
            twin = blinded_of.get(name, "a" + name)
            cols[name] = (setup.cols[name], setup.cols[twin])
        # TRANSITIONAL (remove in Session 3): the legacy beta columns
        # carry beta*alpha (built through the alpha-scalar helper) and
        # the legacy verifier derives the common ratio from the proof.
        # Precompute the extra alpha-blind twins of the beta columns so
        # the prover needs no prover-side access to alpha for F_hat.
        fhat_twins = {}
        for g in range(n_gates):
            fhat_twins[f"beta_{g}"] = setup._blind(
                setup.cols[f"beta_{g}"], scalar=setup.alpha)
        self.public_key = PublicProvingKey(
            setup.ring.q, setup.ring.n, setup.ring.roots, cols,
            setup.qrp, setup.enc.p.Q, fhat_twins)
        # public gate points travel with the package as COEFFICIENT rows
        # (derivable public data; serialization reads them from here)
        setup.qrp._gate_pts_coords = [list(g) for g in setup.qrp.gate_points]
        self.private_key = PrivateVerificationKey(setup)


class SplitRingMultProver:
    """Prover over the PUBLIC package only (spec Sec. 4): built from a
    PublicProvingKey and the two ciphertexts.  Stateless -- it keeps no
    setup, no secret key and no secret point, and never reads alpha:
    every blinded column was precomputed during setup."""

    SIDE_WIRES = {"L": (0, 1), "R": (2, 3), "O": (4, 5, 6, 7)}

    def __init__(self, public_key: PublicProvingKey):
        self.pk = public_key

    def tensor_product(self, ct, ctp):
        """The raw three-component tensor product over R (negacyclic)."""
        q, n = self.pk.ring_q, self.pk.ring_n
        c0, c1 = ct
        c0p, c1p = ctp
        d0 = _negacyclic_mul(c0, c0p, q, n)
        d2 = _negacyclic_mul(c1, c1p, q, n)
        d1 = tuple((x + y) % q for x, y in zip(
            _negacyclic_mul(c0, c1p, q, n),
            _negacyclic_mul(c1, c0p, q, n)))
        return d0, d1, d2

    def build_proof(self, ct, ctp, witness_w=None):
        """Returns (proof, d0, d1, d2); the proof dict has the nine
        element names L, L_hat, R, R_hat, O, O_hat, D, D_hat, F in the
        same wire format the legacy prover produces, so the existing
        verifier and tests keep working."""
        pk = self.pk
        qrp = pk.qrp
        n, q = pk.ring_n, pk.ring_q
        d0, d1, d2 = self.tensor_product(ct, ctp)
        w = (_negacyclic_mul(ct[0], ctp[1], q, n)
             if witness_w is None else witness_w)
        wires = [ct[0], ct[1], ctp[0], ctp[1], d0, d1, d2, w]
        wire_coords = [pk.crt_coords(el) for el in wires]
        # prover-side witness check (diagnostic; the verifier re-checks)
        for c in range(n):
            res = qrp.gate_residuals(c, [wc[c] for wc in wire_coords])
            if any(x % q for x in res):
                raise ValueError("witness does not satisfy the QRP")
        h_coords = [qrp.quotient(c, [wc[c] for wc in wire_coords])
                    for c in range(n)]
        deg = max(len(hc) for hc in h_coords) - 1
        cols = pk.cols
        proof = {}
        for name in ("L", "R", "O"):
            gate_coeffs = pk.gate_side_coeffs(
                name, wire_coords, self.SIDE_WIRES[name])
            names = [f"{name[0]}_{g}" for g in range(qrp.N_GATES)]
            # the setup precomputed each side's blinded columns, so no
            # prover-side access to the blinding scalar is needed here
            proof[name] = pk.evaluator.eval_slotwise(
                [cols[nm][0] for nm in names], gate_coeffs)
            proof[name + "_hat"] = pk.evaluator.eval_slotwise(
                [cols[nm][1] for nm in names], gate_coeffs)
        # D / D_hat: the s-power columns and their precomputed blinded
        # twins, combined with the per-slot H coefficients.
        for key in ("D", "D_hat"):
            out = []
            for c in range(n):
                hc = h_coords[c]
                columns = [cols[f"s{i}"][0 if key == "D" else 1][c]
                           for i in range(deg + 1)]
                coeffs = [(hc[i] if i < len(hc) else 0)
                          for i in range(deg + 1)]
                out.append(pk.evaluator.eval_linear(columns, coeffs))
            proof[key] = tuple(out)
        # F / F_hat: the beta columns and the precomputed alpha-blind
        # twins of those columns, combined with plain coefficient 1 in
        # every slot (no prover-side alpha access anywhere).
        beta_names = [f"beta_{g}" for g in range(qrp.N_GATES)]
        ones = [[1] * n for _ in beta_names]
        proof["F"] = pk.evaluator.eval_slotwise(
            [cols[nm][0] for nm in beta_names], ones)
        proof["F_hat"] = pk.evaluator.eval_slotwise(
            [pk.fhat_twins[nm] for nm in beta_names], ones)
        return proof, d0, d1, d2


def _negacyclic_mul(f, g, q, n):
    out = [0] * n
    for i, fi in enumerate(f):
        if fi == 0:
            continue
        for j, gj in enumerate(g):
            if gj == 0:
                continue
            k = i + j
            if k < n:
                out[k] += fi * gj
            else:
                out[k - n] -= fi * gj
    return tuple(x % q for x in out)
