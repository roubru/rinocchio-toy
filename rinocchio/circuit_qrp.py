"""circuit_qrp.py -- generic arithmetic-circuit QRPs over the negacyclic
ciphertext ring R = Z_q[Y]/(Y^n + 1) with q = 1 (mod 2n) (Stage A.5 of
the project plan; generalizes the hardcoded four-gate QRP in
encoding_ring_mult.py).

Circuit model (spec Section 5)
------------------------------
A wire is an element of R.  Wire 0 is the fixed constant-one wire: the
enforcing forms always include ONE in their output side, so the server
cannot choose its value.  A linear form is a sparse map {wire_id: coeff}
with coefficients in R.  Every constraint is a multiplication triple

    left(a) * right(a) = out(a)

whose output form must reference wire 0 with a nonzero coefficient, so
a plain linear equality L(a) = 0 is compiled as L(a) * ONE = 0.  Every
nonconstant wire belongs to exactly one of three disjoint roles: public
inputs, public outputs, or private intermediate witness wires.

Interpolation (spec Section 5, Sec. 3 of Ganesh et al.)
-------------------------------------------------------
Gate j is evaluated at the public scalar point r_j = j embedded as a
constant polynomial in R (its CRT coordinates are all equal to j, so
pairwise differences r_j - r_k are nonzero scalars, hence units).  For
each wire k the selector polynomials v_k, w_k, y_k in R[X] interpolate
the left / right / output gate values of wire k across the gate points
(Lagrange interpolation over the exceptional set A = F_q^*).  For a full
assignment a:

    T(X)  = prod_j (X - r_j)                     (monic, degree g)
    V(X)  = sum_k a[k] * v_k(X)
    W(X)  = sum_k a[k] * w_k(X)
    Y(X)  = sum_k a[k] * y_k(X)
    P(X)  = V(X) W(X) - Y(X)
    H(X), remainder = divmod(P(X), T(X))

The prover rejects a nonzero remainder before proving.  With deg V, deg
W <= g - 1, P has degree <= 2g - 2 and H degree <= g - 2 (zero
polynomials allowed), so the power columns needed for H are X^0 ..
X^(g-2) plus slack.

All polynomial arithmetic is modulo q; the interpolation variable X is
kept distinct from the ring variable Y.  CRT presentation, encoding and
verification layers live in encoding_ring_mult.py and consume the
generic data structures produced here.
"""

from rinocchio.encoding_ring_mult import (CiphertextRing, poly_add, poly_mul,
                                poly_scale)


def _ONE(ring):
    return (1,) + (0,) * (ring.n - 1)


def _ZERO(ring):
    return (0,) * ring.n


class Circuit:
    """Generic arithmetic circuit over R with one-wire roles.

    Wire 0 is always the constant-one wire (public input role).  Extra
    wires are appended through `add_wire(role)`, roles being
    "input", "output" or "witness" (wires of the same role may be reused
    by several gates).
    """

    def __init__(self, ring: CiphertextRing, name="circuit"):
        self.ring = ring
        self.name = name
        # Wire roles indexed by wire id: wire 0 is the fixed ONE wire.
        self.roles = ["input"]
        self.wire_names = ["ONE"]
        self.constraints = []          # list of (name, left, right, out)

    # -- wire construction ----------------------------------------------------
    def add_wire(self, role, name=None):
        assert role in ("input", "output", "witness"), role
        k = len(self.roles)
        self.roles.append(role)
        self.wire_names.append(name if name is not None else f"x{k}")
        return k

    @property
    def n_wires(self):
        return len(self.roles)

    def input_wires(self):
        """Public wires (constant-one wire plus declared inputs)."""
        return [k for k, r in enumerate(self.roles) if r == "input"]

    def output_wires(self):
        return [k for k, r in enumerate(self.roles) if r == "output"]

    def witness_wires(self):
        return [k for k, r in enumerate(self.roles) if r == "witness"]

    def public_wires(self):
        return self.input_wires()

    # -- constraints ------------------------------------------------------
    def add_gate(self, name, left, right, out):
        """Multiplication gate left*right = out with sparse linear forms
        (dict wire_id -> ring element).  Each form is a sparse linear
        combination of wires; homogeneous linear equalities go through
        `add_linear`, which compiles them into this gate model via the
        ONE wire."""
        self.constraints.append((name, dict(left), dict(right), dict(out)))

    def add_linear(self, name, form):
        """Compile the linear equality form(a) = 0 (evaluated with ring
        products, since coefficients are ring elements) into the
        multiplication model as

            (form(a) + ONE) * ONE = ONE,

        which holds exactly when form(a) = ZERO in R.  The ONE wire on
        the right side keeps the equality inside the gate model and the
        server cannot choose its value."""
        n = self.ring.n
        one = (1,) + (0,) * (n - 1)
        left = dict(form)
        left[0] = ((left[0][0] + 1) % self.ring.q,) + left[0][1:] \
            if 0 in left else one
        self.constraints.append((name, left, {0: one}, {0: one}))

    def gate_count(self):
        return len(self.constraints)

    def fingerprint(self):
        """Stable content identifier (identification only -- the trust
        decision stays with the client's own circuit object)."""
        import hashlib
        h = hashlib.sha256()
        h.update(self.name.encode())
        h.update(str(self.ring.q).encode())
        h.update(str(self.ring.n).encode())
        h.update(",".join(self.roles).encode())
        for name, l, r, o in self.constraints:
            h.update(name.encode())
            for form in (l, r, o):
                for k, c in sorted(form.items()):
                    h.update(f"{k}:{bytes(str(c).encode())}".encode())
        return h.hexdigest()[:16]


def stage_a_tensor_circuit(ring: CiphertextRing, include_switch_blocks=None):
    """The Stage-A raw BGV tensor product as a 4-gate circuit fixture.

    Wires: 0 ONE (fixed), 1 c0, 2 c1, 3 c0', 4 c1' (public inputs),
    5 d0, 6 d1, 7 d2 (public outputs), 8 w = c0*c1' (private witness).

        c0 * c0'  = d0
        c0 * c1'  = w
        c1 * c0'  = d1 - w
        c1 * c1'  = d2

    Linear equalities (e.g. d1 - w) are compiled as multiplication by
    the fixed ONE wire.  `include_switch_blocks` (a callable receiving
    the Circuit) lets Stage B reuse this tensor subcircuit with
    intermediate outputs appended.
    """
    # ONE is the ring identity 1 in the COEFFICIENT basis, so that the
    # gate check ring.mul(l, ONE) == l holds for every wire value l.
    one = (1,) + (0,) * (ring.n - 1)
    neg_one = (ring.q - 1,) + (0,) * (ring.n - 1)
    c = Circuit(ring, name="stage-a-tensor")
    c0 = c.add_wire("input", "c0")
    c1 = c.add_wire("input", "c1")
    c0p = c.add_wire("input", "c0p")
    c1p = c.add_wire("input", "c1p")
    d0 = c.add_wire("output", "d0")
    d1 = c.add_wire("output", "d1")
    d2 = c.add_wire("output", "d2")
    w = c.add_wire("witness", "w")
    c.add_gate("g0_d0", {c0: one}, {c0p: one}, {d0: one})
    c.add_gate("g1_w", {c0: one}, {c1p: one}, {w: one})
    c.add_gate("g2_d1", {c1: one}, {c0p: one},
               {d1: one, w: neg_one})
    c.add_gate("g3_d2", {c1: one}, {c1p: one}, {d2: one})
    if include_switch_blocks is not None:
        include_switch_blocks(c)
    return c


class GenericQRP:
    """Interpolation machinery for a compiled `Circuit`.

    Public data: gate points r_j = j, target polynomial T and the
    scalar Lagrange basis.  The secret evaluation point tau is drawn
    separately (verifier side) and never stored here.
    """

    def __init__(self, ring: CiphertextRing, circuit: Circuit, rng=None):
        from rinocchio.encoding_regev import default_rng
        self.ring = ring
        self.circuit = circuit
        # independent OS-backed randomness by default; tests and
        # reproducible demos inject a seeded rng
        self.rng = rng if rng is not None else default_rng()
        g = circuit.gate_count()
        if g < 1:
            raise ValueError("circuit must have at least one gate")
        self.g = g
        self.points = list(range(g))          # scalar gate points 0..g-1
        # Pairwise differences of distinct scalars in [0, g) are nonzero
        # in F_q (g <= q), hence units in R -- the exceptional-set
        # condition of Sec. 3 holds.
        # Target polynomial T(X) = prod (X - j), coefficients low-to-high.
        self.T = [1]
        for j in self.points:
            self.T = poly_mul(self.T, [-j % ring.q, 1], ring.q)
        # Scalar Lagrange denominators lden[j] = prod_{k != j} (j - k).
        self.lden = []
        for j in self.points:
            d = 1
            for k in self.points:
                if k != j:
                    d = d * ((j - k) % ring.q) % ring.q
            self.lden.append(pow(d, -1, ring.q))
        # Ordinary quotient bound, derived (NOT hardcoded): V, W are
        # wire selectors of degree <= g-1, so
        # deg(V*W - Y) <= 2*(g-1), and T is monic of degree g; a
        # nonzero quotient therefore has degree <= g - 2 (zero/absent
        # when g <= 2).  One slack power covers the blinding terms
        # (the paper's Fig. 2 slack), matching the main nine-wire
        # Circuit.max_quotient_degree convention.
        self.max_h_degree = max(g - 2, 0)
        self.n_powers = self.max_h_degree + 2

    # -- assignment checks --------------------------------------------------
    def assignment_rows(self, a):
        """Per-gate triples (l_j, r_j, o_j) in R for a full assignment
        `a` (list of n ring elements, one per wire)."""
        rows = []
        for _, left, right, out in self.circuit.constraints:
            l = self._eval_form(left, a)
            r = self._eval_form(right, a)
            o = self._eval_form(out, a)
            rows.append((l, r, o))
        return rows

    def _eval_form(self, form, a):
        """Sparse linear combination sum_k coeff_k (*) a[k] in R, where
        (*) is the negacyclic ring product: form coefficients are ring
        elements (e.g. the ONE wire), not scalars."""
        acc = None
        for k, coeff in form.items():
            prod = self.ring.mul(a[k], coeff)
            if acc is None:
                acc = prod
            else:
                acc = tuple((x + y) % self.ring.q
                            for x, y in zip(acc, prod))
        return acc if acc is not None else (0,) * self.ring.n

    def check_assignment(self, a):
        """Verify every gate left*right = out over R; return the rows on
        success, raise ValueError otherwise (prover-side diagnostic)."""
        rows = self.assignment_rows(a)
        for (name, _l, _r, _o), (l, r, o) in zip(self.circuit.constraints,
                                                 rows):
            if self.ring.mul(l, r) != o:
                raise ValueError(f"gate {name} violated by assignment")
        return rows

    # -- interpolation ------------------------------------------------------
    def lagrange_basis(self):
        """Scalar Lagrange basis polynomials L_j(X) for the gate points,
        precomputed once (public data)."""
        q = self.ring.q
        basis = []
        for j in self.points:
            b = [1]
            for k in self.points:
                if k != j:
                    b = poly_mul(b, [-k % q, 1], q)
            basis.append(poly_scale(b, self.lden[j], q))
        return basis

    def selector_poly(self, gate_values, basis=None):
        """Lagrange interpolation of scalar gate values (one scalar in
        F_q per gate point) to a polynomial in F_q[X], low-to-high.
        Used per CRT coordinate / per monomial coefficient."""
        q = self.ring.q
        if basis is None:
            basis = self.lagrange_basis()
        out = []
        for j, v in enumerate(gate_values):
            if v == 0:
                continue
            out = poly_add(out, poly_scale(basis[j], v, q), q)
        return out or [0]

    def selector_poly_ring(self, ring_gate_values, basis=None):
        """Selector polynomial in R[X] for R-valued gate values: every
        coefficient of the basis is scaled by the R element and summed
        (linearity of interpolation; identical to interpolating each
        CRT coordinate separately over the same scalar points)."""
        q = self.ring.q
        if basis is None:
            basis = self.lagrange_basis()
        n = self.ring.n
        out = [(0,) * n for _ in range(len(basis[0]))]
        for j, v in enumerate(ring_gate_values):
            if not any(v):
                continue
            for i, bc in enumerate(basis[j]):
                if bc == 0:
                    continue
                out[i] = tuple((x + bc * vc) % q
                               for x, vc in zip(out[i], v))
        return out

    def wire_selectors(self, a):
        """Selector polynomials for a full assignment.

        For each wire k and gate j, the sparse form coefficient of wire
        k in the gate's left/right/output form is a ring element
        coeff_{jk} in R.  The selector S_k(X) for wire k interpolates
        these coefficients across the gate points coordinatewise:
        S_k[c] is a scalar polynomial in F_q[X] with S_k[c](r_j) =
        coeff_{jk}[c].  Then the combined selector polynomial
        V(X) = sum_k S_k(X) * a[k] satisfies V(r_j) = l_j in R,
        because the combination is coordinatewise scalar multiplication
        and addition (never the negacyclic ring product).

        Returns sel[side][k][c] -> scalar polynomial in F_q[X]."""
        basis = self.lagrange_basis()
        sel = []
        for side in range(3):
            per_wire = []
            for k in range(self.circuit.n_wires):
                per_coord = []
                for c in range(self.ring.n):
                    gate_values = []
                    for (_name, l, r, o) in self.circuit.constraints:
                        form = (l, r, o)[side]
                        coeff = form.get(k)
                        gate_values.append(coeff[c] if coeff else 0)
                    per_coord.append(self.selector_poly(gate_values, basis))
                per_wire.append(per_coord)
            sel.append(per_wire)
        return sel  # [side][wire][coord] -> scalar polynomial

    def _combine(self, sel, a, side):
        """V/W/Y as R[X]: at X-degree i the ring element is the sum over
        wires of sel[side][k](X)-scaled coefficients combined with the
        wire value via the negacyclic ring product.

        Concretely, V(r_j) must equal l_j = sum_k coeff_{jk} (*) a[k],
        and sel[side][k] interpolates coeff_{jk} coordinatewise; the
        per-degree combination therefore uses ring.mul between the
        interpolated coordinate value and the wire value, summed as
        ring elements."""
        q = self.ring.q
        n = self.ring.n
        deg = max((len(p) for kcoord in sel[side] for p in kcoord),
                  default=1)
        out = []
        for i in range(deg):
            acc = (0,) * n
            for k in range(self.circuit.n_wires):
                # interpolated coefficient of wire k at degree i, per
                # coordinate: scalar L_i(X) contributions
                coord_vals = []
                for c in range(n):
                    acc_c = 0
                    for poly in (sel[side][k][c],):
                        if i < len(poly):
                            acc_c = (acc_c + poly[i]) % q
                    coord_vals.append(acc_c)
                term = self.ring.mul(a[k], tuple(coord_vals))
                acc = tuple((x + y) % q for x, y in zip(acc, term))
            out.append(acc)
        return out

    def build_p(self, a):
        """P(X) = V(X)W(X) - Y(X) in R[X] for a full assignment.  V, W,
        Y are returned coordinate-wise: V[c] is a scalar polynomial in
        F_q[X]; the product V*W is the negacyclic ring product per
        X-degree."""
        sel = self.wire_selectors(a)
        V = self._combine(sel, a, 0)
        W = self._combine(sel, a, 1)
        Y = self._combine(sel, a, 2)
        # Re-assemble R[X]: at X-degree i the ring element is the tuple
        # of coordinate polynomials' coefficients.  The product V*W is
        # then the negacyclic ring product per X-degree, and P = V*W - Y
        # must vanish at every gate point for an honest witness.
        q = self.ring.q
        n = self.ring.n
        P = poly_sub(poly_mul_k(V, W, q, n), Y, q)
        return P, (V, W, Y)

    def quotient(self, a):
        """(H, remainder, P, (V, W, Y)) for a full assignment.  P, H and
        the remainder are polynomials in R[X] (coefficients low-to-high,
        each coefficient a length-n tuple); division is coordinatewise
        by the monic scalar T."""
        P, vwy = self.build_p(a)
        n = self.ring.n
        deg = len(P) - 1
        dg = len(self.T) - 1
        quot = [0] * (deg - dg + 1) if deg >= dg else [0]
        rem = list(P)
        if deg >= dg:
            q = self.ring.q
            for i in range(deg - dg, -1, -1):
                coef = rem[i + dg]
                quot[i] = coef
                # subtract coef * T from rem (T monic scalar coefficients)
                add = [tuple((t * c) % q for c in coef) for t in self.T]
                for j, t in enumerate(add):
                    rem[i + j] = poly_sub(rem[i + j], t, q)
        else:
            # deg P < deg T: the quotient is the ZERO polynomial, which
            # must still be R[X]-shaped (one length-n ring tuple per
            # X-degree) for callers that index coefficients.
            quot = [(0,) * n]
            rem = [poly_sub(row, [0], self.ring.q) if row else [0]
                   for row in rem]
        return quot, rem, P, vwy

    def h_coeffs(self, a):
        """Quotient coefficients (the H that D = LC(Power, H_coeffs)
        encodes), PADDED with zero ring tuples to the power-column
        count n_powers (the documented padding contract)."""
        H, rem, _, _ = self.quotient(a)
        while len(H) < self.n_powers:
            H = H + [(0,) * self.ring.n]
        return H

    def tau(self, rng=None):
        """Draw the secret evaluation point as a scalar unit distinct
        from all gate points (spec: secret unit tau from the remaining
        scalar set)."""
        rng = rng or self.rng
        q = self.ring.q
        bad = set(self.points)
        while True:
            x = rng.randrange(1, q)
            if x not in bad:
                return x

    def T_at(self, x):
        """T evaluated at a scalar x in F_q (used for the unit check)."""
        acc = 0
        for c in reversed(self.T):
            acc = acc * x % self.ring.q
            acc = (acc + c) % self.ring.q
        return acc

    def power_column_evals(self, x):
        """Scalar evaluations x^i for the power columns, i = 0..n_powers-1."""
        out = []
        acc = 1
        for _ in range(self.n_powers):
            out.append(acc)
            acc = acc * x % self.ring.q
        return out


# -- polynomial helpers over Z_q and R (coefficients low-to-high) ----
def poly_mul_k(V, W, q, n):
    """Product of two polynomials whose coefficients are ring elements
    (tuples in R_q = Z_q[Y]/(Y^n + 1)): each scalar product is the
    negacyclic ring multiplication."""
    def ring_mul(f, g):
        out = [0] * n
        for i, fi in enumerate(f):
            if fi == 0:
                continue
            for j, gj in enumerate(g):
                if gj == 0:
                    continue
                k = i + j
                if k < n:
                    out[k] = (out[k] + fi * gj) % q
                else:
                    out[k - n] = (out[k - n] - fi * gj) % q
        return out

    out = [(0,) * n for _ in range(len(V) + len(W) - 1)]
    for i, vi in enumerate(V):
        for j, wj in enumerate(W):
            term = ring_mul(vi, wj)
            out[i + j] = tuple((x + y) % q for x, y in zip(out[i + j], term))
    return out


def poly_sub(f, g, q):
    """Subtract coefficientwise; supports both scalar coefficients and
    ring-element (tuple) coefficients."""
    n = max(len(f), len(g))
    sample = f[0] if f else g[0]
    zero = 0 if isinstance(sample, int) else (0,) * len(sample)
    out = []
    for i in range(n):
        x = f[i] if i < len(f) else zero
        y = g[i] if i < len(g) else zero
        if isinstance(x, tuple):
            out.append(tuple((u - v) % q for u, v in zip(x, y)))
        else:
            out.append((x - y) % q)
    return out


def poly_divmod(f, g, q):
    """Synthetic division of f by MONIC g over Z_q; returns (quotient,
    remainder) with coefficients low-to-high."""
    f = list(f)
    while len(f) and f[-1] == 0:
        f.pop()
    dg = len(g) - 1
    deg_f = len(f) - 1
    if deg_f < dg:
        return [0], f
    quot = [0] * (deg_f - dg + 1)
    rem = list(f)
    for i in range(deg_f, dg - 1, -1):
        c = rem[i]
        if c == 0:
            continue
        quot[i - dg] = c
        for j, gj in enumerate(g):
            rem[i - dg + j] = (rem[i - dg + j] - c * gj) % q
    while len(rem) and rem[-1] == 0:
        rem.pop()
    return quot, rem