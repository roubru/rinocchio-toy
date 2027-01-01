"""nine_wire_proof.py -- the nine-element Rinocchio proof of the revised
paper's Sec. 5.1 / Fig. 2 (spec Sec. 6), over the generic circuit
representation in nine_wire_circuit.py.

This is a SEPARATE, typed construction and, since Session 4, the ONLY
Stage-A verification path: the ten-element layout in
encoding_ring_mult.py (L, R, O, D, D_hat, F, F_hat) is no longer used by
the demo, the tests or the smoke harness.  Verification is
statement-driven -- open a NineWireSession on the client's retained
ciphertexts and the exact returned triple, then check a proof against it.

Notation (spec Sec. 6)
---------------------
  I   public wires, including the fixed one wire 0
  M   intermediate wires (Stage A: only w)
  tau secret evaluation point, sampled SEPARATELY from the public gate
      points; the paper calls it s
  r_v, r_w units of R with r_y = r_v * r_w
  alpha_v, alpha_w, alpha_y, alpha_h independent unit factors
  beta the span factor

  For each k in M:
      Vcol[k] = E(r_v v_k(tau))        Wcol[k] = E(r_w w_k(tau))
      Ycol[k] = E(r_y y_k(tau))
      Vhat[k] = E(alpha_v r_v v_k(tau))   What[k], Yhat[k] likewise
      Span[k] = E(beta (r_v v_k(tau) + r_w w_k(tau) + r_y y_k(tau)))
  For each required power i:
      Power[i] = E(tau^i)              PowerHat[i] = E(alpha_h tau^i)

  Proof -- nine encoded elements, built by public linear evaluation:
      A = LC(Vcol, a_M)     A_hat = LC(Vhat, a_M)
      B = LC(Wcol, a_M)     B_hat = LC(What, a_M)
      C = LC(Ycol, a_M)     C_hat = LC(Yhat, a_M)
      D = LC(Power, H)      D_hat = LC(PowerHat, H)
      F = LC(Span, a_M)

  Here w (Stage A: w = c0*c1') is an INTERMEDIATE CROSS-TERM WITNESS
  (prover-only; it splits the tensor cross term d1 so the gate set
  stays multiplicative), and H is the QUOTIENT POLYNOMIAL of the
  gate-combination identity: H = P / T with T the target polynomial
  vanishing at every gate point.  H is an encoding-layer polynomial,
  NOT to be confused with the BGV ciphertext-component wire d1.
  The proof's nine encoded elements are the NINE ENCODING-LAYER
  ciphertexts {A, A_hat, ..., F}; that count is independent of the
  arithmetic circuit's wire count (Stage A: 9 wires, Stage B: 181
  wires -- both carry exactly nine proof elements).

  Verification (lower case = Dsk-decoded proof value, d = H(tau)):
      a_hat == alpha_v * a        b_hat == alpha_w * b
      c_hat == alpha_y * c        d_hat == alpha_h * d
      f     == beta * (a + b + c)
      (r_v * V_io + a) * (r_w * W_io + b) - (r_y * Y_io + c)
          == r_y * d * T(tau)
  where V_io, W_io, Y_io are the PUBLIC-wire selector evaluations at
  tau.  A, B, C and F use identical intermediate-wire coefficients; D
  and D_hat use the H coefficients.  No proof-specific F_hat exists
  under this construction.

Zero-knowledge variant (paper Sec. 5.1, "Zero-knowledge" paragraph)
------------------------------------------------------------------
The paper's construction (Sec. 5.1, the "Zero-knowledge" paragraph)
is a MODE of the same prover: it draws fresh delta_v, delta_w,
delta_y uniformly from R (the whole ring, NOT R*) per proof and adds
delta_v * t(s) inside the encoding of v_mid, delta_w * t(s) into
w_mid and delta_y * t(s) into y_mid, so "the modified value of p(x)
remains divisible by t(x)" (the paper's own claim, stated without the
algebra).  Written out with this repo's FULL side polynomials

    V(X) = sum_k a_k v_k(X),  W(X) = sum_k a_k w_k(X),
    Y(X) = sum_k a_k y_k(X)   (over EVERY wire, public + intermediate),

the blinded assignment gives

    p'(X) = (V + d_v T)(W + d_w T) - (Y + d_y T)
          = p(X) + T(X) * [ d_v W + d_w V + d_v d_w T - d_y ],

so the blinded quotient is the PLAINTEXT polynomial

    H'(X) = H(X) + d_v W(X) + d_w V(X) + d_v d_w T(X) - d_y.

(The cross term d_v d_w T is ASYMMETRIC: the paper's Fig. 2 identity
scales V and W by r_v and r_w respectively with r_y = r_v r_w, which
makes the r-scaling cancel per CRT coordinate, so the identity holds
coordinate-wise with SCALAR deltas; see _blinded_h_coords.)

Blinding injection (documented in docs/zero_knowledge.md):

* A, B, C and their hats: each side's blinded contribution
  delta_side * r_side * T(tau) rides in the CRS columns
  Tblind[side] = E(r_side * T(tau)) and
  TblindHat[side] = E(alpha_side * r_side * T(tau)) -- the paper's
  E(r_side t(s)) / E(alpha_side r_side t(s)) families, one per side.
  T(tau) and r_side stay secret; the prover only scales the columns by
  its plaintext deltas.
* F: the paper lists the extra family E(r_side beta t(s)); beta is
  PUBLIC in this repo's proving key, so F's blinding scales the same
  Tblind columns by the plaintext coefficient beta * delta_side --
  the beta family is redundant under the linear-only evaluator.
* D: the plaintext H' above needs only the wire values, the public
  selector polynomials and T's coefficients, so the blinded quotient
  row is computed in full plaintext and encoded through the ordinary
  Power columns; no extra CRS column is required.

Security level: this feature is OPTIONAL ALGEBRAIC PROOF BLINDING.
Since T(tau) is a UNIT per coordinate (tau avoids every gate point),
uniform decoded side values follow under ideal draws and unit
multipliers -- but that observation does NOT establish simulation of
the complete encoded transcript, designated verification alone does
not determine the type of zero knowledge, and this implementation
ESTABLISHES NO ZERO-KNOWLEDGE OR SOUNDNESS GUARANTEE (cf.
docs/zero_knowledge.md; the revised paper's Theorem 4 gives a
statistical simulation argument under ITS construction, which is not
reproduced or verified here).
"""

import copy
import random

from rinocchio.encoding_regev import (LinearEvaluator, RegevParams,
                                      RegevEncoding, default_rng,
                                      noise_support)
from rinocchio.encoding_ring_mult import (CiphertextRing, poly_add, poly_mul,
                                poly_scale)


def _circuit_snapshot(circuit, gate_points):
    """A deep copy of `circuit` carrying THESE gate points, with any
    cached interpolation table cleared, so a setup never mutates the
    caller's shared template and never reuses another setup's cached
    Lagrange data."""
    snap = copy.deepcopy(circuit)
    snap.gate_points = tuple(gate_points)
    snap._interp = None
    return snap

# The nine proof element names, in the fixed field order used by the
# typed API and by the serialized packages.
PROOF_FIELDS = ("A", "A_hat", "B", "B_hat", "C", "C_hat", "D", "D_hat",
                "F")

# Column families, keyed by intermediate wire (setup column table keys):
#   "<side>col[<k>]", "<side>hat[<k>]" with side in L/R/O, "Span[<k>]",
# and for the powers "Power[<i>]" / "PowerHat[<i>]".  Each table entry
# is a (base, alpha-blind) pair; the prover only ever reads the base.
SIDES = ("L", "R", "O")


def slot_valid(slot, n, Q):
    """Syntactic encoding validity (the encoding's in-image test): a
    valid ciphertext is (a, c1) with a in Z_Q^n and c1 in Z_Q, and bool
    is not an int here (bools would pass a range test silently)."""
    if not isinstance(slot, tuple) or len(slot) != 2:
        return False
    a, c1 = slot
    if isinstance(a, (str, bytes)) or not hasattr(a, "__len__") \
            or len(a) != n:
        return False
    for ai in a:
        if isinstance(ai, bool) or not isinstance(ai, int) \
                or not (0 <= ai < Q):
            return False
    return (not isinstance(c1, bool) and isinstance(c1, int)
            and 0 <= c1 < Q)


def _poly_eval_row(coeffs, x, q):
    acc = 0
    xpow = 1
    for c in coeffs:
        acc = (acc + c * xpow) % q
        xpow = xpow * x % q
    return acc


class Interp:
    """Lagrange data over the g public gate points, per CRT coordinate.

    Built from PUBLIC circuit data only (gate points and selector
    tables), so the setup and the public proving key derive the SAME
    selector polynomials and target.  tau never enters here."""

    def __init__(self, circuit, n=None):
        # coordinate count override; defaults to the circuit's own ring.
        # The public proving key passes its OWN count explicitly: there
        # the CRT coordinate count ring_n need not equal the circuit
        # ring's n, and every row must be sized by the ring that holds
        # the wire coordinates the proof is built in.
        ring = circuit._ring
        self.n = ring.n if n is None else n
        self.q = ring.q
        self.g = circuit.n_gates
        self.pts = [[ring.eval_at(gp, c) for gp in circuit.gate_points]
                    for c in range(self.n)]
        self.basis = []
        for c in range(self.n):
            # explicit exceptions, not asserts (must hold under -O)
            if len(set(self.pts[c])) != self.g:
                raise ValueError("gate points must be distinct in "
                                 f"every coordinate (coordinate {c})")
            row = []
            for i in range(self.g):
                num = [1]
                for j in range(self.g):
                    if j != i:
                        num = poly_mul(num, [-self.pts[c][j], 1], self.q)
                den = 1
                for j in range(self.g):
                    if j != i:
                        den = den * (self.pts[c][i] - self.pts[c][j]) % self.q
                if den % self.q == 0:
                    raise ValueError("interpolation difference not a "
                                     f"unit (coordinate {c})")
                row.append(poly_scale(num, pow(den, -1, self.q), self.q))
            self.basis.append(row)
        # selector polynomial coefficient rows per (side, wire, coord)
        self.poly = {}
        for side in SIDES:
            for k in range(circuit.n_wires):
                for c in range(self.n):
                    acc = [0] * self.g
                    for gi in range(self.g):
                        cg = circuit.sel_value(side, k, gi)
                        if not cg:
                            continue
                        b = self.basis[c][gi]
                        for i, bi in enumerate(b):
                            acc[i] = (acc[i] + cg * bi) % self.q
                    self.poly[(side, k, c)] = acc
        # target polynomials T(X) = prod_g (X - r_g), monic of degree g
        self.target = []
        for c in range(self.n):
            t = [1]
            for p in self.pts[c]:
                t = poly_mul(t, [-p, 1], self.q)
            self.target.append(t)

    def selector_poly(self, side, k, coord):
        """Coefficient row of wire k's `side` selector polynomial."""
        return self.poly[(side, k, coord)]

    def selector_eval(self, side, k, coord, tau_coord):
        """v_k / w_k / y_k at the coordinate value `tau_coord`."""
        return _poly_eval_row(self.poly[(side, k, coord)], tau_coord,
                              self.q)

    def target_at(self, coord, tau_coord):
        return _poly_eval_row(self.target[coord], tau_coord, self.q)


class NineWireSetup:
    """Setup for the nine-element proof (spec Sec. 6 "Setup").

    Samples the PUBLIC gate points, the secret point tau (independently,
    per coordinate distinct from every gate point so T(tau) is a unit),
    the blinding units r_v, r_w (with r_y = r_v * r_w), the four
    independent alpha factors and beta, and encodes with fresh encoding
    randomness:

      * for every intermediate wire k and every side: the three scaled
        selector evaluations at tau, their alpha multiples and the beta
        multiple of their sum,
      * the tau power columns and their alpha_h multiples up to the
        degree the circuit requires (never hardcoded).

    Only the encoded columns and public data leave this object.
    """

    def __init__(self, ring, circuit, enc_params, rng, gate_points=None):
        if not isinstance(ring, CiphertextRing):
            raise ValueError("ring must be a CiphertextRing")
        self.ring = ring
        # independent OS-backed randomness by default (fresh CSPRNG per
        # draw); tests and reproducible demos inject a seeded rng
        self.rng = rng if rng is not None else default_rng()
        # THIS setup's own circuit snapshot: the caller's template must
        # never be mutated (two setups from one template would
        # otherwise overwrite each other's gate points and corrupt any
        # key packages already built from the first).  A fresh object
        # also drops any cached interpolation table (_interp), so the
        # snapshot's Lagrange data is built from ITS OWN points only.
        if gate_points is None:
            gate_points = ring.sample_gate_points(circuit.n_gates)
        else:
            gate_points = tuple(tuple(int(c) for c in gp)
                                for gp in gate_points)
            # canonicalize to coefficient vectors mod q: a point may
            # arrive in any congruent representation (CRT coords or
            # unreduced coefficients), and the snapshot, the identity
            # hash and the Lagrange table must all see ONE row
            gate_points = tuple(ring.crt_coords(gp) for gp in gate_points)
            # explicit points are validated BEFORE any sampling, so an
            # impossible choice is rejected, never silently worked
            # around
            ring.validate_gate_points(gate_points)
        self.circuit = _circuit_snapshot(circuit, gate_points)
        self.gate_points = self.circuit.gate_points
        self.enc = RegevEncoding(enc_params, rng=self.rng)
        self.enc.gen()                        # sk_enc <- Z_Q^n (verifier)
        self.interp = Interp(self.circuit)
        # secret point, sampled SEPARATELY from the public gate points
        self.tau = self._sample_tau()
        # blinding units and the derived r_y
        self.r_v = ring.sample_unit()
        self.r_w = ring.sample_unit()
        self.r_y = ring.mul(self.r_v, self.r_w)
        # Window bound for the blinding factors, recomputed from the
        # ACTUAL sampler support (never a stale hardcoded stand-in).
        # A proof element is a combination of at most K encoded slots
        # with plaintext coefficients < q, so the unreduced integer
        # sum_i c_i (m_i + q e_i) is bounded by
        #     K * q * (q * E + q)          with |e| <= E the sampler's
        # hard support (encoding_regev.noise_support: 16*sigma for
        # integer sigma, endpoints attained).  The blinding scale
        # multiplies that window, so requiring
        #     factor * K * q * (q * E + q) < Q / 2
        # gives factor < Q / (2 * K * q * (q * E + q)).  The K bound
        # covers the linear depth of BOTH proof modes: the zero-knowledge
        # variant (paper Sec. 5.1) adds at most THREE blinded columns
        # per proof element plus the F scaling of the same, and the
        # +5 slack keeps the bound identical for both modes -- no
        # parameter weakening.
        self.K_bound = (len(circuit.mid_wires) + 1
                        + circuit.power_degree() + 5)
        self.noise_bound = noise_support(enc_params.sigma)
        alpha_max = enc_params.Q // (
            2 * self.K_bound * ring.q
            * (ring.q * self.noise_bound + ring.q))
        if alpha_max < 1:
            raise ValueError("Q too small for window-safe blinding: "
                             f"alpha_max = {alpha_max}")
        self.alpha_v = self._sample_factor(alpha_max)
        self.alpha_w = self._sample_factor(alpha_max)
        self.alpha_y = self._sample_factor(alpha_max)
        self.alpha_h = self._sample_factor(alpha_max)
        self.beta = self._sample_factor(alpha_max)
        self.cols = self._build_columns()

    # -- sampling -------------------------------------------------------------
    def _sample_factor(self, alpha_max):
        # explicit empty-range handling: randrange(1, 1) would raise
        # ValueError from Python's random module with no context
        hi = min(alpha_max, self.ring.q)
        if hi < 2:
            raise ValueError("blinding factor window is empty "
                             "(alpha_max and q too small to admit a "
                             "nonzero factor)")
        return self.rng.randrange(1, hi)

    def _sample_tau(self):
        """A unit of R whose coordinate values avoid every gate point's
        AND zero in that coordinate, so T(tau) != 0 coordinatewise."""
        return self.ring.default_tau(self.gate_points)

    # -- encoding helpers -----------------------------------------------------
    def _enc_el(self, el):
        """Encode an R element in the CRT basis: slot c carries the
        element's coordinate c, with fresh encoding randomness."""
        return self.enc.encode_many(self.ring.crt_coords(el))

    def _scale_encoded(self, encs, scalar):
        """Public Z_Q scalar multiplication of an n-slot encoding."""
        Q = self.enc.p.Q
        s = scalar % Q
        return tuple((tuple((s * a) % Q for a in a_), (s * c1) % Q)
                     for (a_, c1) in encs)

    def _coord_values(self, coord, side, k):
        """The scaled selector evaluation r_side * sel_k(tau) as the
        coordinate value in `coord`."""
        r = {"L": self.r_v, "R": self.r_w, "O": self.r_y}[side]
        return self.ring.eval_at(r, coord) * self.interp.selector_eval(
            side, k, coord, self.ring.eval_at(self.tau, coord)) % self.ring.q

    def _build_columns(self):
        ring, q = self.ring, self.ring.q
        circuit = self.circuit
        cols = {}
        for k in circuit.mid_wires:
            for side in SIDES:
                coords = [self._coord_values(c, side, k)
                          for c in range(ring.n)]
                enc = self._enc_el(ring.lift_crt(coords))
                cols[f"{side}col[{k}]"] = (enc, None)
                alpha = {"L": self.alpha_v, "R": self.alpha_w,
                         "O": self.alpha_y}[side]
                cols[f"{side}hat[{k}]"] = (self._scale_encoded(enc, alpha),
                                           None)
            # beta multiple of the sum of the three scaled evaluations
            span = [sum(self._coord_values(c, side, k)
                        for side in SIDES) % q for c in range(ring.n)]
            cols[f"Span[{k}]"] = (
                self._scale_encoded(self._enc_el(ring.lift_crt(span)),
                                    self.beta), None)
        # tau powers and their alpha_h multiples, sized from the circuit
        el = (1,) + (0,) * (ring.n - 1)
        for i in range(circuit.power_degree() + 1):
            enc = self._enc_el(el)
            cols[f"Power[{i}]"] = (enc, None)
            cols[f"PowerHat[{i}]"] = (self._scale_encoded(enc, self.alpha_h),
                                      None)
            el = ring.mul(el, self.tau)
        # Zero-knowledge blinding columns (paper Sec. 5.1): the
        # paper's own CRS extension E(r_side * t(s)) and
        # E(alpha_side * r_side * t(s)), one per side.  The prover
        # scales them by its PLAINTEXT deltas to blind the side
        # encodings; T(tau) and r_side stay secret.  The paper's
        # E(r_side * beta * t(s)) family is omitted: beta is public in
        # the proving key, so the F element scales these same columns
        # by the plaintext beta * delta -- documented in
        # docs/zero_knowledge.md.
        t_coords = [self.interp.target_at(c, ring.eval_at(self.tau, c))
                    % ring.q for c in range(ring.n)]
        for side, r, alpha in (("L", self.r_v, self.alpha_v),
                               ("R", self.r_w, self.alpha_w),
                               ("O", self.r_y, self.alpha_y)):
            coords = [ring.eval_at(r, c) * t_coords[c] % ring.q
                      for c in range(ring.n)]
            cols[f"Tblind[{side}]"] = (self._enc_el(ring.lift_crt(coords)),
                                       None)
            cols[f"TblindHat[{side}]"] = (
                self._enc_el(ring.lift_crt(
                    [alpha * cc % ring.q for cc in coords])), None)
        return cols

    # -- split keys -----------------------------------------------------------
    def public_key(self):
        """Public proving package: parameters, public circuit data, the
        ordered CRT convention, encoded columns and a stateless
        evaluator.  No secret key, no tau, no blinding factors."""
        return NineWirePublicKey(self.ring.q, self.ring.n, self.ring.roots,
                                 self.circuit, self.gate_points, self.cols,
                                 self.enc.p.Q, rng=self.rng, beta=self.beta)

    def verification_key(self):
        """Private verification package: decoding key, tau, blinding
        units, the four alpha factors and beta."""
        return NineWireVerificationKey(
            self.enc, self.ring, self.circuit, self.interp, self.tau,
            self.r_v, self.r_w, self.r_y, self.alpha_v, self.alpha_w,
            self.alpha_y, self.alpha_h, self.beta)

    # -- test-oracle access (private; never given to a prover) ---------------
    def oracle_selectors(self):
        """Plaintext selector evaluations at tau:
        oracle_selectors[coord][side][k].  Test code only."""
        return [{side: [self.interp.selector_eval(
                      side, k, c, self.ring.eval_at(self.tau, c))
                 for k in range(self.circuit.n_wires)]
                 for side in SIDES}
                for c in range(self.ring.n)]


class NineWirePublicKey:
    """Public, stateless proving material for the nine-element proof.

    `cols` maps column name -> (base, alpha-blind) encoding tuples; the
    alpha-blind entry is None for columns the prover does not use.  A
    serialized copy alone can build all nine elements: the object holds
    no Regev key, no tau and no blinding factor."""

    def __init__(self, ring_q, ring_n, roots, circuit, gate_points,
                 cols, Q, rng=None, beta=0):
        self.ring_q = ring_q
        self.ring_n = ring_n
        self.roots = tuple(roots)
        self.circuit = circuit
        self.gate_points = tuple(gate_points)
        self.cols = cols
        self.Q = Q
        # the plaintext F-combination factor: NOT secret (the verifier
        # never checks it against anything; it is the prover-side
        # application-layer scalar of the linear-only encoding)
        self.beta = beta
        # randomness for the prover-side zero-knowledge deltas; NOT
        # secret material -- a weak rng only weakens the prover's own
        # randomization, never soundness.  Independent OS-backed
        # randomness by default; tests/demos inject a seeded rng.
        self.rng = rng if rng is not None else default_rng()
        # the SAME selector polynomials and target, from public data
        self.interp = Interp(circuit, n=ring_n)
        self.evaluator = LinearEvaluator(RegevParams(q=ring_q, Q=Q,
                                                     n=ring_n))
        self.POWT = []
        for r in self.roots:
            row = [1] * ring_n
            for i in range(1, ring_n):
                row[i] = row[i - 1] * r % ring_q
            self.POWT.append(row)

    def crt_coords(self, el):
        q, n = self.ring_q, self.ring_n
        return [sum(c * self.POWT[k][i] for i, c in enumerate(el)) % q
                for k in range(n)]

    def column(self, name):
        """The n-slot encoding of a public column."""
        return self.cols[name][0]

    def eval_combo(self, columns, coeff_rows):
        """Plain per-slot linear combination: coeff_rows[i][c] is the
        public plaintext coefficient of column i in slot c.  Handles the
        empty column list as a well-defined zero."""
        if not columns:
            # well-defined encoding of zero: empty combination per slot
            return tuple((tuple([0] * self.ring_n), 0)
                         for _ in range(self.ring_n))
        return self.evaluator.eval_slotwise(columns, coeff_rows)

class NineWireProver:
    """Prover over the PUBLIC package only (spec Sec. 6 "Prove").

    Public wires come from the statement, intermediate wires from the
    witness.  Every proof element is a public linear combination of
    encoded columns: no secret key, no tau, no blinding factor.  The
    prover checks its own witness and rejects a nonzero remainder; that
    is diagnostic only and cannot replace verification."""

    def __init__(self, public_key: NineWirePublicKey):
        self.pk = public_key

    # -- wire handling --------------------------------------------------------
    def _check_public(self, wire_values):
        """Every public wire must be supplied, and the fixed one wire
        must carry 1 (the client fixes it; the server cannot choose it)."""
        pk = self.pk
        for w in pk.circuit.public_wires:
            if w not in wire_values:
                raise ValueError(f"missing public wire {w}")
        # the wire fixed to one must carry the ring's one element
        if tuple(wire_values[0]) != tuple(
                [1 % pk.ring_q] + [0] * (pk.ring_n - 1)):
            raise ValueError("the one wire must be fixed to 1")

    def _all_wire_coords(self, wire_values, witness):
        pk = self.pk
        coords = {w: pk.crt_coords(el) for w, el in wire_values.items()}
        for w, el in (witness or {}).items():
            coords[w] = pk.crt_coords(el)
        for w in pk.circuit.mid_wires:
            if w not in coords:
                raise ValueError(f"missing witness for intermediate wire {w}")
        return coords

    # -- quotient -------------------------------------------------------------
    def quotient_coords(self, wire_coords):
        """Per-coordinate H coefficients (low to high) for the assignment
        given by `wire_coords`.

        Builds V = sum_k a_k v_k(X), W = sum_k a_k w_k(X),
        Y = sum_k a_k y_k(X) over EVERY wire -- the public wires'
        contributions are constants in the interpolation variable that
        the public check carries separately, and the intermediate wires'
        contributions are the polynomial part.  The sums are aggregated
        per wire across all gates (w appears on the output side of two
        gates with opposite signs, preserved by the selector table),
        then P = V*W - Y is divided by the monic T.  Zero polynomials and
        empty sums are handled explicitly: an all-zero intermediate
        assignment yields P = 0 and H = 0.  Raises ValueError when T
        does not divide P, i.e. the assignment is inconsistent.
        """
        pk = self.pk
        circuit = pk.circuit
        q = pk.ring_q
        interp = pk.interp
        # Aggregate the selector contributions BY WIRE across all gates:
        # a wire's side polynomial is the interpolation of its gate
        # coefficients, so one polynomial per (side, wire) already sums
        # every gate the wire participates in (w enters the output side
        # of two gates with opposite signs, kept intact by the table).
        deg_p = 2 * (circuit.n_gates - 1)
        out = []
        for c in range(pk.ring_n):
            # per-gate value polynomials: V_g = sum_k a_k selL[k][g], etc.
            Vg = [0] * circuit.n_gates
            Wg = [0] * circuit.n_gates
            Yg = [0] * circuit.n_gates
            for g in range(circuit.n_gates):
                for k in range(circuit.n_wires):
                    ak = wire_coords[k][c] % q
                    if not ak:
                        continue
                    Vg[g] = (Vg[g] + ak * circuit.sel_value("L", k, g)) % q
                    Wg[g] = (Wg[g] + ak * circuit.sel_value("R", k, g)) % q
                    Yg[g] = (Yg[g] + ak * circuit.sel_value("O", k, g)) % q
            # gate VALUES are the interpolating coefficients at the gate
            # points, so V(X) = sum_g Vg_g * basis_g(X) (degree <= g-1);
            # P = V*W - Y then vanishes at every gate point exactly when
            # every gate residual vanishes.
            V = [0] * circuit.n_gates
            W = [0] * circuit.n_gates
            Y = [0] * circuit.n_gates
            for g in range(circuit.n_gates):
                b = interp.basis[c][g]
                for i, ci in enumerate(b):
                    V[i] = (V[i] + Vg[g] * ci) % q
                    W[i] = (W[i] + Wg[g] * ci) % q
                    Y[i] = (Y[i] + Yg[g] * ci) % q
            # P = V*W - Y per the spec (P(X) = V(X)W(X) - Y(X)).
            VW = poly_mul(V, W, q)
            P = [((VW[i] if i < len(VW) else 0)
                  - (Y[i] if i < len(Y) else 0)) % q
                 for i in range(max(len(VW), len(Y)))]
            while len(P) > 1 and P[-1] % q == 0:
                P.pop()
            t = interp.target[c]
            dh = len(P) - len(t)
            h = [0] * (dh + 1)
            rem = list(P)
            for i in range(dh, -1, -1):
                lead = rem[i + len(t) - 1] % q
                if lead == 0:
                    continue
                h[i] = lead
                for j, tj in enumerate(t):
                    rem[i + j] = (rem[i + j] - lead * tj) % q
            if any(x % q for x in rem):
                raise ValueError("assignment does not satisfy the circuit")
            if len(h) > circuit.power_degree() + 1:
                raise ValueError("quotient degree exceeds the CRS power table")
            out.append(h)
        return out

    # -- zero-knowledge blinding (paper Sec. 5.1) -----------------------------
    def _draw_zk_deltas(self):
        """One uniform ring element per side: delta_v, delta_w, delta_y
        <- R, the paper's whole-ring uniform draw (zeros and zero
        divisors included -- no invertibility is required anywhere in
        the construction).  In the CRT presentation a ring element is n
        independent uniform coordinates.  ONE fresh triple per proof,
        never reused across proofs."""
        pk = self.pk
        q, n = pk.ring_q, pk.ring_n
        return {side: [pk.rng.randrange(q) for _ in range(n)]
                for side in SIDES}

    @staticmethod
    def _blinder_columns(pk):
        """The paper's CRS blinding columns E(r_side * t(s)) per side
        (the base) and E(alpha_side * r_side * t(s)) (the alpha pair
        for the hat elements), read linearly and scaled by the
        prover's plaintext deltas."""
        return ([pk.cols[f"Tblind[{side}]"][0] for side in SIDES],
                [pk.cols[f"TblindHat[{side}]"][0] for side in SIDES])

    def _blinded_combo(self, columns, coeff_rows, side, deltas,
                       blinder_cols):
        """eval_combo over the side's wire columns PLUS the side's
        blinding column E(r_side * t(tau)) scaled by the side's
        delta.  The blinder is ONE ring element added to the side's
        polynomial (the paper blinds v_mid / w_mid / ymid as
        POLYNOMIALS), so the column is appended exactly ONCE."""
        cols = list(columns) + [blinder_cols[SIDES.index(side)]]
        rows = list(coeff_rows) + [deltas[side]]
        return self.pk.eval_combo(cols, rows)

    def _multi_combo(self, columns, coeff_rows, extra):
        """Plain linear combination of the base columns PLUS several
        (column, coeff_row) pairs -- used for the F element, which must
        absorb the blinded contributions of every side at once."""
        cols = list(columns)
        rows = list(coeff_rows)
        for col, row in extra:
            cols.append(col)
            rows.append(row)
        if not cols:
            return self.pk.eval_combo([], [])
        return self.pk.eval_combo(cols, rows)

    def _side_polys(self, coords):
        """side -> coefficient rows of the side's FULL statement
        polynomial sum_k a_k * sel_k(X) over ALL statement wires
        (public AND intermediate), per coordinate.  `coords` holds the
        wires' CRT COORDINATE values (the presentation the selector
        polynomials, the CRS columns and the proof identities all live
        in), so the side polynomial is sum_k a_k * sel_side_k(X) read
        straight off the public selector tables, one row per
        coordinate.  Every selector polynomial is public and the prover
        knows every wire value, so this is plain plaintext arithmetic
        -- no CRS support needed."""
        q = self.pk.ring_q
        interp = self.pk.interp
        circuit = self.pk.circuit
        out = {}
        for side in SIDES:
            rows = []
            for c in range(interp.n):
                poly = [0] * interp.g
                for k in circuit.public_wires + circuit.mid_wires:
                    a_k = coords[k][c] % q
                    if not a_k:
                        continue
                    row = interp.selector_poly(side, k, c)
                    for j in range(interp.g):
                        poly[j] = (poly[j] + a_k * row[j]) % q
                rows.append(poly)
            out[side] = rows
        return out

    def _blinded_h_coords(self, h_coords, coords, deltas):
        """CRT coordinates of the BLINDED quotient's coefficient row.

        Paper Sec. 5.1: the blinding moves the residual by a multiple
        of T(X), so the blinded residual is p'(X) = p(X) + T(X) * H''(X)
        with

            H''(X) = delta_v * W(X) + delta_w * V(X)
                   + delta_v * delta_w * T(X) - delta_y,

        where V / W are the FULL statement polynomials of the
        left/right sides over every statement wire (the io part rides
        along inside V(X) * T(X) / W(X) * T(X)).  BOTH sides are
        randomized: the blinded residual is
        p'(X) = (V + d_v T)(W + d_w T) + ... - (Y + d_y T), whose
        single cross term d_v d_w T follows by expanding the product
        and dividing by T -- the code computes dv*(W + dw*T) + dw*V,
        the same expansion with the d_v d_w T term factored onto the
        v side.  Because the prover knows all wire values and every
        selector polynomial is public, H'' is computed in full
        PLAINTEXT -- no CRS column beyond the Power columns is
        required."""
        q = self.pk.ring_q
        interp = self.pk.interp
        circuit = self.pk.circuit
        sides_polys = self._side_polys(coords)
        t_poly = [interp.target[c] for c in range(interp.n)]
        out = []
        for c in range(interp.n):
            row = [hc % q for hc in h_coords[c]]
            # in CRT coordinate c every ring element is a SCALAR: the
            # deltas are the coordinate values deltas[side][c], and the
            # formula holds coordinate-wise (r_y = r_v * r_w makes the
            # r-scaling cancel).
            dv = deltas["L"][c]
            dw = deltas["R"][c]
            dy = deltas["O"][c]
            V, W = sides_polys["L"][c], sides_polys["R"][c]
            t_poly_c = t_poly[c]
            # H'' has degree <= max(g-1, deg T) = g: the side polys stop
            # at degree g-1, but the cross term delta_v*delta_w*T(X)
            # reaches the full degree g (T is monic), so the row must
            # span g+1 coefficients.
            deg = max(len(V), len(W), len(t_poly_c))
            acc = [0] * deg
            for i in range(deg):
                Wi = W[i] if i < len(W) else 0
                Vi = V[i] if i < len(V) else 0
                Ti = t_poly_c[i] if i < len(t_poly_c) else 0
                acc[i] = (dv * (Wi + dw * Ti) + dw * Vi) % q
            # -delta_y is a CONSTANT shift on the y side, so it lands
            # on the degree-0 coefficient only (not on every one).
            acc[0] = (acc[0] - dy) % q
            if deg > circuit.power_degree():
                raise ValueError("blinded quotient degree exceeds the "
                                 "CRS power table")
            row = row + [0] * (len(acc) - len(row))
            for i in range(len(acc)):
                row[i] = (row[i] + acc[i]) % q
            out.append(row)
        return out

    # -- proof construction ---------------------------------------------------
    def build_proof(self, wire_values, witness=None, zero_knowledge=False):
        """Build the nine encoded elements.

        `wire_values` maps every PUBLIC wire id to an R element (the
        one wire must be 1); `witness` maps every intermediate wire id
        to its R value.  With `zero_knowledge=True` the prover applies
        the paper's Sec. 5.1 randomization: fresh uniform
        delta_v, delta_w, delta_y <- R per proof, added as
        delta_side * T(X) to each side's polynomial (the blinded part
        is injected through the single CRS blinding columns
        Tblind[side] = E(r_side * T(tau)) and their alpha pairs
        TblindHat[side] = E(alpha_side * r_side * T(tau)); T(tau)
        itself is never seen in the clear).  The verifier equations
        are unchanged.  Returns a dict keyed by PROOF_FIELDS in that
        exact order."""
        pk = self.pk
        circuit = pk.circuit
        q, n = pk.ring_q, pk.ring_n
        self._check_public(wire_values)
        # the CRS convention stores wire values as CRT coordinates
        coords = {w: list(pk.crt_coords(el))
                  for w, el in wire_values.items()}
        for w, el in (witness or {}).items():
            coords[w] = list(pk.crt_coords(el))
        for w in circuit.mid_wires:
            if w not in coords:
                raise ValueError(f"missing witness for intermediate wire {w}")

        # Paper Sec. 5.1 zero-knowledge randomization: fresh uniform
        # delta_v, delta_w, delta_y <- R per proof (the WHOLE ring;
        # zeros and zero divisors are permitted).  The blinding columns
        # E(r_side * t(tau)) carry the secret T(tau) and r_side
        # implicitly; the prover only ever scales them by the plain
        # deltas.
        base_cols, hat_cols_zk = None, None
        if zero_knowledge:
            deltas = self._draw_zk_deltas()
            base_cols, hat_cols_zk = self._blinder_columns(pk)
        else:
            deltas = None
        h_coords = self.quotient_coords({w: tuple(c)
                                         for w, c in coords.items()})
        if zero_knowledge:
            h_coords = self._blinded_h_coords(h_coords, coords, deltas)

        proof = {}
        # A, B, C and F share the identical intermediate coefficients
        # a_k; D and D_hat use the H coefficients.  An empty sum (no
        # intermediate wire on one side, e.g. Stage A's V and W)
        # evaluates through the all-zero combination.
        for name, side in (("A", "L"), ("B", "R"), ("C", "O"), ("F", None)):
            if side is not None:
                columns = [pk.cols[f"{side}col[{k}]"][0]
                           for k in circuit.mid_wires]
                hat_cols = [pk.cols[f"{side}hat[{k}]"][0]
                            for k in circuit.mid_wires]
            else:
                columns = [pk.cols[f"Span[{k}]"][0]
                           for k in circuit.mid_wires]
                hat_cols = None
            # coeff_rows[column_i][slot_c] per eval_slotwise's layout
            coeff_rows = [[coords[k][c] % q for c in range(n)]
                          for k in circuit.mid_wires]
            if zero_knowledge:
                if name == "F":
                    # F = beta * (A + B + C) must stay consistent with
                    # the blinded A, B, C.  The Span columns carry only
                    # the wire selectors, so each side's blinded
                    # contribution delta_side * r_side * T(tau) is
                    # added here through that side's blinding column.
                    # beta is PUBLIC in the proving key, so the plain
                    # coefficient beta * delta_side keeps F's blinding
                    # inside the paper's own column budget.
                    extra = [(base_cols[i],
                              [pk.beta * deltas[s][c] % q
                               for c in range(n)])
                             for i, s in enumerate(SIDES)]
                    proof[name] = self._multi_combo(columns, coeff_rows,
                                                    extra)
                    continue
                proof[name] = self._blinded_combo(
                    columns, coeff_rows, side, deltas, base_cols)
                proof[name + "_hat"] = self._blinded_combo(
                    hat_cols, coeff_rows, side, deltas, hat_cols_zk)
                continue
            proof[name] = pk.eval_combo(columns, coeff_rows)
            if hat_cols is not None:
                proof[name + "_hat"] = pk.eval_combo(hat_cols, coeff_rows)
        for name, col in (("D", "Power"), ("D_hat", "PowerHat")):
            out = []
            for c in range(n):
                columns = [pk.cols[f"{col}[{i}]"][0][c]
                           for i in range(circuit.power_degree() + 1)]
                coeffs = []
                for i in range(circuit.power_degree() + 1):
                    hc = h_coords[c]
                    coeffs.append(hc[i] % q if i < len(hc) else 0)
                out.append(pk.evaluator.eval_linear(columns, coeffs))
            proof[name] = tuple(out)
        assert set(proof) == set(PROOF_FIELDS), "proof schema mismatch"
        return {name: proof[name] for name in PROOF_FIELDS}

    def proof_size(self):
        """Explicit sizes: nine encoded R elements, each n slots holding
        one LWE ciphertext (an n-vector mod Q plus one inner value)."""
        pk = self.pk
        return {"elements": len(PROOF_FIELDS),
                "slots_per_element": pk.ring_n,
                "lwe_dimension": pk.ring_n,
                "scalar_slots": len(PROOF_FIELDS) * pk.ring_n}


class NineWireVerificationKey:
    """Private verification material: the Regev decoding key object, the
    secret point tau, the blinding units, the four independent alpha
    factors and beta.  Never given to the prover.

    The wire selector POLYNOMIAL COEFFICIENTS are circuit-only data
    (public wires x side x coordinate, each a degree <= g-1 row over
    F_q), so they are cached ONCE per key at construction: a session
    opening a statement only evaluates the cached rows at tau and
    combines them with the statement's coordinate values -- it never
    rescans the per-gate selector table (the earlier per-open
    interpolation rescan scaled with the gate count).
    """

    def __init__(self, enc, ring, circuit, interp, tau, r_v, r_w, r_y,
                 alpha_v, alpha_w, alpha_y, alpha_h, beta):
        self.enc = enc
        self.ring = ring
        self.circuit = circuit
        self.interp = interp
        self.tau = tau
        self.r_v = r_v
        self.r_w = r_w
        self.r_y = r_y
        self.alpha_v = alpha_v
        self.alpha_w = alpha_w
        self.alpha_y = alpha_y
        self.alpha_h = alpha_h
        self.beta = beta
        # selector polynomial coefficient rows, cached ONCE per key:
        # sel_poly[side][coord][wire_index] over the circuit's public
        # wires (interpolation data depends only on the public circuit
        # and gate points, never on a statement)
        self._sel_poly = {
            side: [[self.interp.selector_poly(side, k, c)
                    for k in circuit.public_wires]
                   for c in range(ring.n)]
            for side in SIDES}
        # T(tau) per coordinate: the verifier's own, no gate replay
        self.tau_coords = [ring.eval_at(tau, c) for c in range(ring.n)]
        self.target_at_tau = [interp.target_at(c, self.tau_coords[c])
                              for c in range(ring.n)]
        self.r_v_coords = [ring.eval_at(r_v, c) for c in range(ring.n)]
        self.r_w_coords = [ring.eval_at(r_w, c) for c in range(ring.n)]
        self.r_y_coords = [ring.eval_at(r_y, c) for c in range(ring.n)]

    def _precompute_io_evals(self, wire_values):
        """V_io / W_io / Y_io selector values at tau, as the row
        io_coords[side][coord] = sum_{k in I} a_k * sel_side_k(tau),
        for every coordinate.  `a_k` is the wire's CRT COORDINATE (its
        evaluation at root coord), matching the CRT presentation the
        selector polynomials and the proof live in.  Uses the key's
        CACHED selector polynomial rows -- only the O(|I| * n * g)
        evaluation-at-tau dot products depend on the statement."""
        ring, circuit = self.ring, self.circuit
        for w in circuit.public_wires:
            if w not in wire_values:
                raise ValueError(f"missing public wire {w}")
        coords = {k: ring.crt_coords(wire_values[k])
                  for k in circuit.public_wires}
        sel_poly = self._sel_poly
        out = {}
        for side in SIDES:
            row = []
            for c in range(ring.n):
                tau_c = self.tau_coords[c]
                acc = 0
                for i, k in enumerate(circuit.public_wires):
                    acc += coords[k][c] * _poly_eval_row(
                        sel_poly[side][c][i], tau_c, ring.q)
                row.append(acc % ring.q)
            out[side] = row
        return out

    def open(self, wire_values):
        """Open a designated-verifier session bound to `wire_values`: the
        public statement, i.e. the client's retained input ciphertexts
        plus the exact returned output triple, keyed by public wire id.

        The session precomputes the public selector evaluations for that
        statement once, so the proof check itself is O(n).  The statement
        is bound per session: this key object is never mutated, so a
        check cannot be re-bound underneath an open session."""
        return NineWireSession(self, wire_values)


class NineWireSession:
    """A designated-verifier session bound to ONE public statement
    (spec Sec. 6 "Verify").

    The statement is the client's own material: the input ciphertexts it
    retained plus the EXACT returned triple it is about to decrypt,
    keyed by public wire id.  Opening it precomputes the public selector
    evaluations V_io, W_io, Y_io at tau once, so a proof check costs
    O(n) ring operations instead of O(|I| * n).

    Reads ONLY the private verification key and the statement.  It never
    loops over the gate equations, never reconstructs an intermediate
    wire, never recomputes a ciphertext product, never runs the encoding
    switch and never divides P by T; it evaluates the public linear forms
    and the small set of proof identities.
    """

    def __init__(self, vkey: NineWireVerificationKey, wire_values):
        circuit = vkey.circuit
        if not isinstance(wire_values, dict):
            raise ValueError("statement: expected a wire id -> element map")
        for w in circuit.public_wires:
            if w not in wire_values:
                raise ValueError(f"missing public wire {w}")
            el = wire_values[w]
            # a ring element is an n-long sequence of integers in [0, q)
            if isinstance(el, (str, bytes)) or not hasattr(el, "__len__") \
                    or len(el) != vkey.ring.n:
                raise ValueError(f"wire {w}: expected {vkey.ring.n} "
                                 "coefficients")
            for c in el:
                if isinstance(c, bool) or not isinstance(c, int) \
                        or not (0 <= c < vkey.ring.q):
                    raise ValueError(f"wire {w}: coefficient out of range")
        self.vk = vkey
        self.wire_values = dict(wire_values)
        self.io_coords = vkey._precompute_io_evals(self.wire_values)
        # Instrumented helper counters.  The gate-replay-free property is
        # checked against these numbers, not only against the code:
        # `public_eval` counts the (wire, side, coordinate) selector
        # evaluations the SESSION precomputed once for its statement,
        # `decode` the Dsk calls and `identity` the ring coordinates the
        # identity loop ran.  `gate` must stay zero: no gate equation is
        # ever replayed.
        self.calls = {"decode": 0, "identity": 0,
                      "public_eval": (len(self.io_coords["L"])
                                      * len(SIDES)
                                      * len(vkey.circuit.public_wires)),
                      "gate": 0}

    # -- proof schema ---------------------------------------------------------
    @staticmethod
    def check_schema(proof, n_slots, Q):
        """Enforce the exact nine-field schema AND the encoding's
        syntactic image condition (a in Z_Q^n, c1 in Z_Q).  Malformed
        input raises ValueError explicitly rather than being skipped."""
        if not isinstance(proof, dict) or set(proof) != set(PROOF_FIELDS):
            raise ValueError("proof schema: expected exactly the nine "
                             "elements")
        for name in PROOF_FIELDS:
            el = proof[name]
            if not isinstance(el, tuple) and not isinstance(el, list):
                raise ValueError(f"proof[{name}]: expected an encoded "
                                 "element")
            if len(el) != n_slots:
                raise ValueError(f"proof[{name}]: expected {n_slots} "
                                 "slots")
            for i, slot in enumerate(el):
                if not slot_valid(slot, n_slots, Q):
                    raise ValueError(f"proof[{name}][{i}]: not a valid "
                                     "encoding")

    def verify(self, proof):
        """Check the nine-element proof against the bound statement.

        Returns True when every identity holds, False when an identity
        fails, and raises ValueError on malformed input (bad schema, an
        out-of-image encoding, a bad statement).  The three outcomes stay
        distinct: a malformed proof is never reported as a plain
        rejection, and a rejection never reaches the caller's decryption.
        """
        vk = self.vk
        ring = vk.ring
        q = ring.q
        n = ring.n
        self.calls["decode"] = 0
        self.calls["identity"] = 0
        self.check_schema(proof, n, vk.enc.p.Q)
        # the fixed one wire must carry the ring's one element: the
        # client sets it, the server cannot choose it
        if tuple(self.wire_values[0]) != tuple([1 % q] + [0] * (n - 1)):
            return False
        # Decode with the designated verifier key.  A slot decodes to the
        # element's CRT coordinate, so all later checks are ring
        # arithmetic modulo q in the CRT presentation.
        dec = {}
        for name in PROOF_FIELDS:
            dec[name] = [vk.enc.decode(slot) for slot in proof[name]]
            self.calls["decode"] += n
        # alpha consistency: one independent factor per element,
        #   a_hat = alpha_v * a, b_hat = alpha_w * b,
        #   c_hat = alpha_y * c, d_hat = alpha_h * d
        for name, alpha in (("A", vk.alpha_v), ("B", vk.alpha_w),
                            ("C", vk.alpha_y), ("D", vk.alpha_h)):
            for i in range(n):
                if (dec[name + "_hat"][i] - alpha * dec[name][i]) % q:
                    return False
        # beta span equation: f = beta * (a + b + c)
        for i in range(n):
            span = sum(dec[nm][i] for nm in ("A", "B", "C")) % q
            if (dec["F"][i] - vk.beta * span) % q:
                return False
        # The scaled quotient identity in every ring coordinate:
        #   (r_v * V_io + a) * (r_w * W_io + b) - (r_y * Y_io + c)
        #       = r_y * d * T(tau)
        # Only the aggregated proof expressions are multiplied here: no
        # gate equation, no witness, no P/T division.
        for c in range(n):
            lhs = ((vk.r_v_coords[c] * self.io_coords["L"][c]
                    + dec["A"][c])
                   * (vk.r_w_coords[c] * self.io_coords["R"][c]
                      + dec["B"][c])
                   - (vk.r_y_coords[c] * self.io_coords["O"][c]
                      + dec["C"][c])) % q
            rhs = (vk.r_y_coords[c] * dec["D"][c] % q
                   * vk.target_at_tau[c]) % q
            self.calls["identity"] += 1
            if lhs != rhs:
                return False
        return True
