"""encoding_ring_mult.py -- the shared ring/QRP algebra underpinning the
Stage-A Rinocchio SNARK (Sec. 7 of Ganesh, Nitulescu & Soria-Vazquez
2021) for RAW BGV ciphertext multiplication.  This module now holds only
the reusable pieces -- the negacyclic ciphertext ring CiphertextRing,
the QRP data structure RingMultQRP, the q-finding helper and the
plain-polynomial helpers.  The proof machinery lives in
nine_wire_proof.py (nine-element statement-bound prover/verifier),
nine_wire_stage_a.py (Stage-A statement adapter) and
nine_wire_keys.py (public/private key packaging).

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
public sum d1 into its two products, giving FOUR multiplication gates
c0*c0' = d0, c0*c1' = w, c1*c0' = d1 - w, c1*c1' = d2 over four gate
coordinates; the target t(X) = prod_g (X - r_g) has degree 4.  The
statement, wire wiring, CRS layout and nine-element proof are built in
nine_wire_proof.py / nine_wire_stage_a.py / nine_wire_keys.py on top of
the RingMultQRP and CiphertextRing primitives defined here.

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
        # a base >= q carries no information (a % q == 0 makes every
        # powering 0), so it must be SKIPPED: without this, q = 17 was
        # declared composite because the base-17 witness never runs.
        if a % q == 0:
            continue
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
        # explicit exceptions, not asserts: ring prerequisites must not
        # silently disappear under `python3 -O`
        if not is_prime(q):
            raise ValueError("ciphertext modulus must be prime")
        if q % (2 * n) != 1:
            raise ValueError("q = 1 (mod 2n) for full splitting")
        if not (n & (n - 1) == 0 and n >= 2):
            raise ValueError("n must be a power of 2 >= 2")
        self.q = q
        self.n = n
        # independent OS-backed randomness by default (fresh CSPRNG per
        # draw); tests and reproducible demos inject a seeded rng
        from rinocchio.encoding_regev import default_rng
        self.rng = rng if rng is not None else default_rng()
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

    # -- gate-point selection and validation (the SINGLE definition,
    #    shared by NineWireSetup, Stage A, Stage B, the demos and the
    #    benchmarks) -----------------------------------------------
    def sample_gate_points(self, g):
        """g pairwise-distinct gate points with pairwise UNIT
        differences.  Per CRT coordinate a random element can collide
        with another point's coordinate (probability g/q per pair), so
        rejection sampling retries until all n coordinate columns are
        pairwise distinct."""
        pts = []
        coord_sets = [set() for _ in range(self.n)]
        while True:
            pt = self.sample_unit()
            coords = self.crt_coords(pt)
            if all(v not in cs for v, cs in zip(coords, coord_sets)):
                pts.append(pt)
                for v, cs in zip(coords, coord_sets):
                    cs.add(v)
                if len(pts) == g:
                    return tuple(pts)

    def default_gate_points(self, g):
        """Deterministic default for a ring that fully splits mod the
        chosen q: the constant polynomials 0, 1, ..., g-1 (a scalar is
        invertible mod q whenever it is nonzero, and distinct scalars
        give pairwise-difference units).  Requires the ring to be a
        split prime ring: all n CRT coordinates of a constant equal the
        constant itself, so coordinates can coincide for non-split
        rings -- check per coordinate, do not assume."""
        if g > self.q - 1:
            raise ValueError("not enough distinct scalar gate points")
        pts = tuple((k,) + (0,) * (self.n - 1) for k in range(g))
        for pt in pts:
            self.validate_gate_point(pt)
        # pairwise unit differences: distinct scalars in [0, q) differ
        # by a nonzero scalar, which is a unit
        self.validate_gate_points(pts)
        return pts

    def default_tau(self, gate_points):
        """A unit secret point outside the public gate points in EVERY
        coordinate, so T(tau) = prod_g (tau - r_g) is a unit: every
        coordinate value must avoid every gate coordinate value AND be
        nonzero.  Random with retry; deterministic under an injected
        seeded rng."""
        gp_coords = [self.crt_coords(gp) for gp in gate_points]
        bad = [set(col) | {0} for col in zip(*gp_coords)]
        while True:
            coords = [self.rng.randrange(1, self.q) for _ in range(self.n)]
            if all(v not in bad[c] for c, v in enumerate(coords)):
                return self.lift_crt(coords)

    def validate_gate_point(self, pt):
        """A usable gate point is a UNIT (all n CRT coordinates
        nonzero); check it per coordinate, never by assumption."""
        coords = self.crt_coords(pt)
        for c, v in enumerate(coords):
            if v == 0:
                raise ValueError(
                    f"gate point has zero CRT coordinate {c}: not a unit")
        return coords

    def validate_gate_points(self, gate_points):
        """Validate a full gate-point list: one point per gate, each
        coordinate column pairwise distinct (equivalently every
        pairwise difference a unit of R).  Raises ValueError listing
        the failing gate pair and coordinate."""
        for g, pt in enumerate(gate_points):
            if len(pt) != self.n:
                raise ValueError(
                    f"gate point {g} must have n={self.n} coefficients")
            self.validate_gate_point(pt)
        coord_cols = [self.crt_coords(pt) for pt in gate_points]
        for c in range(self.n):
            seen = {}
            for g, col in enumerate(coord_cols):
                v = col[c]
                if v in seen:
                    raise ValueError(
                        f"gate points {seen[v]} and {g} are not "
                        f"pairwise-distinct in CRT coordinate {c} "
                        "(difference is not a unit)")
                seen[v] = g
        return coord_cols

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


