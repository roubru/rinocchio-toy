"""nine_wire_proof.py -- the nine-element Rinocchio proof of the revised
paper's Sec. 5.1 / Fig. 1 (spec Sec. 6), over the generic circuit
representation in nine_wire_circuit.py.

This is a SEPARATE, typed construction.  The Session-2 path in
encoding_ring_mult.py (RingMultSetup / SplitRingMultProver /
RingMultVerifier and its L, R, O, D, D_hat, F, F_hat proof layout) keeps
working untouched until Session 4 can switch both ends together; nothing
here feeds an old verifier.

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

  Verification (lower case = decoded proof value, d = H(tau)):
      a_hat == alpha_v * a        b_hat == alpha_w * b
      c_hat == alpha_y * c        d_hat == alpha_h * d
      f     == beta * (a + b + c)
      (r_v * V_io + a) * (r_w * W_io + b) - (r_y * Y_io + c)
          == r_y * d * T(tau)
  where V_io, W_io, Y_io are the PUBLIC-wire selector evaluations at
  tau.  A, B, C and F use identical intermediate-wire coefficients; D
  and D_hat use the H coefficients.  No proof-specific F_hat exists
  under this construction.
"""

import random

from encoding_regev import LinearEvaluator, RegevParams, RegevEncoding
from encoding_ring_mult import (CiphertextRing, poly_add, poly_mul,
                                poly_scale)

# The nine proof element names, in the fixed field order used by the
# typed API and by the serialized packages.
PROOF_FIELDS = ("A", "A_hat", "B", "B_hat", "C", "C_hat", "D", "D_hat",
                "F")

# Column families, keyed by intermediate wire (setup column table keys):
#   "<side>col[<k>]", "<side>hat[<k>]" with side in L/R/O, "Span[<k>]",
# and for the powers "Power[<i>]" / "PowerHat[<i>]".  Each table entry
# is a (base, alpha-blind) pair; the prover only ever reads the base.
SIDES = ("L", "R", "O")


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

    def __init__(self, circuit):
        ring = circuit._ring
        self.q = ring.q
        self.n = ring.n
        self.g = circuit.n_gates
        self.pts = [[ring.eval_at(gp, c) for gp in circuit.gate_points]
                    for c in range(self.n)]
        self.basis = []
        for c in range(self.n):
            assert len(set(self.pts[c])) == self.g, \
                "gate points must be distinct in every coordinate"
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
                assert den % self.q, "interpolation difference not a unit"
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
        assert isinstance(ring, CiphertextRing)
        self.ring = ring
        self.rng = rng if rng is not None else random
        if gate_points is None:
            gate_points = tuple(ring.sample_unit()
                                for _ in range(circuit.n_gates))
        circuit.gate_points = tuple(gate_points)
        self.circuit = circuit
        self.gate_points = circuit.gate_points
        self.enc = RegevEncoding(enc_params, rng=self.rng)
        self.enc.gen()                        # sk_enc <- Z_q^n (verifier)
        self.interp = Interp(circuit)
        # secret point, sampled SEPARATELY from the public gate points
        self.tau = self._sample_tau()
        # blinding units and the derived r_y
        self.r_v = ring.sample_unit()
        self.r_w = ring.sample_unit()
        self.r_y = ring.mul(self.r_v, self.r_w)
        # Window bound for the blinding factors.  A proof element is a
        # combination of at most K encoded slots with coefficients < q,
        # so its centered integer is bounded by K * q * factor * (q*E + q)
        # with |e| <= E for the encoding noise; requiring that inside
        # Q/2 gives factor < Q / (2 * K * q^2 * (q*E + q)).
        self.K_bound = (len(circuit.mid_wires)
                        + circuit.power_degree() + 2)
        self.noise_bound = 4                  # |e| <= 3 (binomial stand-in)
        alpha_max = enc_params.Q // (
            2 * self.K_bound * ring.q * ring.q
            * (ring.q * self.noise_bound + ring.q))
        assert alpha_max >= 1, "Q too small for window-safe blinding"
        self.alpha_v = self._sample_factor(alpha_max)
        self.alpha_w = self._sample_factor(alpha_max)
        self.alpha_y = self._sample_factor(alpha_max)
        self.alpha_h = self._sample_factor(alpha_max)
        self.beta = self._sample_factor(alpha_max)
        self.cols = self._build_columns()

    # -- sampling -------------------------------------------------------------
    def _sample_factor(self, alpha_max):
        return self.rng.randrange(1, min(alpha_max, self.ring.q))

    def _sample_tau(self):
        """A unit of R whose coordinate values avoid every gate point's
        in that coordinate, so T(tau) != 0 coordinatewise."""
        ring = self.ring
        gate_coord_vals = [[ring.eval_at(gp, c) for gp in self.gate_points]
                           for c in range(ring.n)]
        while True:
            coords = []
            ok = True
            for c in range(ring.n):
                tv = self.rng.randrange(1, ring.q)
                if tv in gate_coord_vals[c]:
                    ok = False
                    break
                coords.append(tv)
            if ok:
                return ring.lift_crt(coords)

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
        return cols

    # -- split keys -----------------------------------------------------------
    def public_key(self):
        """Public proving package: parameters, public circuit data, the
        ordered CRT convention, encoded columns and a stateless
        evaluator.  No secret key, no tau, no blinding factors."""
        return NineWirePublicKey(self.ring.q, self.ring.n, self.ring.roots,
                                 self.circuit, self.gate_points, self.cols,
                                 self.enc.p.Q)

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
                 cols, Q):
        self.ring_q = ring_q
        self.ring_n = ring_n
        self.roots = tuple(roots)
        self.circuit = circuit
        self.gate_points = tuple(gate_points)
        self.cols = cols
        self.Q = Q
        # the SAME selector polynomials and target, from public data
        self.interp = Interp(circuit)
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

    # -- proof construction ---------------------------------------------------
    def build_proof(self, wire_values, witness=None):
        """Build the nine encoded elements.

        `wire_values` maps every PUBLIC wire id to an R element (the
        one wire must be 1); `witness` maps every intermediate wire id
        to its R value.  Returns a dict keyed by PROOF_FIELDS in that
        exact order."""
        pk = self.pk
        circuit = pk.circuit
        q, n = pk.ring_q, pk.ring_n
        self._check_public(wire_values)
        coords = self._all_wire_coords(wire_values, witness)
        h_coords = self.quotient_coords(coords)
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
    factors and beta.  Never given to the prover."""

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

    def verifier(self):
        return NineWireVerifier(self)


class NineWireVerifier:
    """Designated-verifier check of the nine-element proof (spec Sec. 6
    "Verify").

    Reads ONLY the private key, the public statement (the retained input
    ciphertexts and the returned output ciphertexts), the public wire
    values and the proof.  It never loops over the gate equations, never
    reconstructs an intermediate wire, never recomputes a ciphertext
    product and never divides P by T: it evaluates the public linear
    forms and the small set of proof identities.
    """

    def __init__(self, vkey: NineWireVerificationKey):
        self.vk = vkey

    # -- proof schema ---------------------------------------------------------
    @staticmethod
    def check_schema(proof, n_slots):
        if not isinstance(proof, dict) or set(proof) != set(PROOF_FIELDS):
            raise ValueError("proof schema: expected exactly the nine "
                             "elements")
        for name in PROOF_FIELDS:
            el = proof[name]
            if not isinstance(el, tuple) and not isinstance(el, list):
                raise ValueError(f"proof[{name}]: expected an encoded element")
            if len(el) != n_slots:
                raise ValueError(f"proof[{name}]: expected {n_slots} slots")
            for i, slot in enumerate(el):
                if not isinstance(slot, tuple) or len(slot) != 2:
                    raise ValueError(f"proof[{name}][{i}]: expected [a, c1]")

    def verify(self, wire_values, proof):
        """`wire_values` maps every public wire id to the ring element
        the client retained (inputs) or received (outputs).  Returns
        False when an equation fails; raises ValueError on a malformed
        schema instead of silently accepting bad input."""
        vk = self.vk
        ring = vk.ring
        q = ring.q
        circuit = vk.circuit
        self.check_schema(proof, ring.n)
        for w in circuit.public_wires:
            if w not in wire_values:
                raise ValueError(f"missing public wire {w}")
        # the wire fixed to one must carry the ring's one element
        if tuple(wire_values[0]) != tuple(
                [1 % q] + [0] * (ring.n - 1)):
            return False
        # decode every proof element slotwise (image check + Dsk)
        dec = {}
        for name in PROOF_FIELDS:
            vals = []
            for slot in proof[name]:
                if not vk.enc.is_valid_encoding(slot):
                    return False
                vals.append(vk.enc.decode(slot))
            dec[name] = vals
        # alpha consistency: an independent factor per element
        for name, alpha in (("A", vk.alpha_v), ("B", vk.alpha_w),
                            ("C", vk.alpha_y), ("D", vk.alpha_h)):
            for i in range(ring.n):
                if (dec[name + "_hat"][i] - alpha * dec[name][i]) % q:
                    return False
        # beta span equation
        for i in range(ring.n):
            span = sum(dec[nm][i] for nm in ("A", "B", "C")) % q
            if (dec["F"][i] - vk.beta * span) % q:
                return False
        # public contributions at tau, then the scaled quotient identity
        #   (r_v V_io + a)(r_w W_io + b) - (r_y Y_io + c) = r_y d T(tau)
        rv = [ring.eval_at(vk.r_v, c) for c in range(ring.n)]
        rw = [ring.eval_at(vk.r_w, c) for c in range(ring.n)]
        ry = [ring.eval_at(vk.r_y, c) for c in range(ring.n)]
        # the public selector evaluations sum_{k in I} a_k sel_side_k(tau);
        # a_k is the wire's CRT COORDINATE c (its evaluation at root c),
        # not its raw coefficient at index c -- the selector table and
        # the proof both live in the CRT presentation.
        wcoords = {k: ring.crt_coords(wire_values[k])
                   for k in circuit.public_wires}
        contrib = {side: [sum(wcoords[k][c]
                              * vk.interp.selector_eval(
                                  side, k, c,
                                  ring.eval_at(vk.tau, c))
                              for k in circuit.public_wires) % q
                          for c in range(ring.n)]
                   for side in SIDES}
        for c in range(ring.n):
            lhs = ((rv[c] * contrib["L"][c] + dec["A"][c])
                   * (rw[c] * contrib["R"][c] + dec["B"][c])
                   - (ry[c] * contrib["O"][c] + dec["C"][c])) % q
            rhs = (ry[c] * dec["D"][c] % q
                   * vk.interp.target_at(c, ring.eval_at(vk.tau, c))) % q
            if lhs != rhs:
                return False
        return True
