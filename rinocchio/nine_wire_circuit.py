"""nine_wire_circuit.py -- generic QRP circuit representation (spec
Sec. 5) and the nine-element Rinocchio proof flow of the paper's
Sec. 5.1, Fig. 2 (the supplied 2021 PDF's edition; spec Sec. 6).

Everything here is NEW and independent of the Session-2 code path in
encoding_ring_mult.py, which keeps working unchanged until Session 4 can
switch both ends together.

Wire roles
----------
Wire 0 is the FIXED ONE wire: its value is 1 in every coordinate, the
client sets it, and the server cannot choose it.  Every other wire
belongs to exactly one of

  I  public wires    -- public inputs plus public outputs (the paper's
                        I/O set), available to the verifier,
  M  intermediate    -- private witness wires (in Stage A only `w`).

The wire order and the three disjoint roles stay explicit below.

Gates
-----
A gate g is a triple of sparse linear forms (left, right, out) over the
wires with left * right = out.  The circuit below fixes

  * g distinct public gate points r[0..g-1], their pairwise differences
    units of R (invertible interpolation denominators),
  * one secret point tau, sampled SEPARATELY from the gate points,

and builds the selector polynomials v_k, w_k, y_k by interpolating the
k-th coefficients of the three forms across the gate points, per CRT
coordinate.  The target T(X) = prod_g (X - r_g) is monic of degree g.
"""


# CRT-coefficient helpers (reused from the Session-2 module: same math,
# no dependency on the Session-2 proof structure)
from rinocchio.encoding_ring_mult import poly_mul, poly_scale


class LinearForm:
    """A sparse linear form: wire id -> coefficient in Z_q."""

    __slots__ = ("terms",)

    def __init__(self, terms):
        self.terms = {int(w): int(c) for w, c in terms.items() if c}

    def coeff(self, wire):
        return self.terms.get(wire, 0)

    def wires(self):
        return tuple(sorted(self.terms))

    def __eq__(self, other):
        return isinstance(other, LinearForm) and self.terms == other.terms

    def __repr__(self):
        return f"LinearForm({self.terms!r})"


class Circuit:
    """Generic arithmetic circuit: named wires with explicit roles plus
    multiplication gates over them.

    Wires are given in order; `public_inputs` and `public_outputs` are
    index ranges into that order.  Wire 0 MUST be the fixed one wire and
    MUST appear in `public_inputs`.  Every other wire is either a public
    output or an intermediate witness wire.

    `gate_points` are the g public interpolation points as ring elements
    (coefficients, not coordinates); they must have pairwise invertible
    differences.
    """

    def __init__(self, name, wire_names, public_inputs, public_outputs,
                 gates, gate_points, ring):
        self.name = name
        self.wire_names = tuple(wire_names)
        self.n_wires = len(wire_names)
        self._ring = ring
        self.public_inputs = tuple(public_inputs)
        self.public_outputs = tuple(public_outputs)
        # gate points may be supplied by the caller or sampled by Setup
        self.gate_points = () if gate_points is None else tuple(gate_points)
        self.n_gates = len(gates)
        assert not gate_points or len(self.gate_points) == self.n_gates, \
            "one public gate point per gate"
        assert 0 in self.public_inputs, "the fixed one wire is public"
        assert not (set(self.public_inputs) & set(self.public_outputs)), \
            "public inputs and outputs must be disjoint"
        # every wire that is not declared public is intermediate
        roles = ["mid"] * self.n_wires
        for w in self.public_inputs:
            roles[w] = "input"
        for w in self.public_outputs:
            roles[w] = "output"
        roles[0] = "one"
        self.roles = roles
        # I = public wires including the fixed one; M = intermediate
        self.public_wires = tuple(sorted(set(self.public_inputs)
                                         | set(self.public_outputs)))
        self.mid_wires = tuple(k for k in range(self.n_wires)
                               if roles[k] == "mid")
        self.gates = tuple(gates)
        # selector tables, side -> wire -> gate value
        self.sel = {"L": {}, "R": {}, "O": {}}
        for side, idx in (("L", 0), ("R", 1), ("O", 2)):
            table = {k: tuple(0 for _ in range(self.n_gates))
                     for k in range(self.n_wires)}
            for g, gate in enumerate(gates):
                for w, c in gate[idx].terms.items():
                    row = list(table[w])
                    row[g] = (row[g] + c) % ring.q
                    table[w] = tuple(row)
            self.sel[side] = table
        # lazily built interpolation tables (see _interp)
        self._interp = None

    # -- role helpers --------------------------------------------------------
    def side_of(self, wire):
        return self.roles[wire]

    def sel_value(self, side, wire, g):
        return self.sel[side][wire][g]

    # -- selector polynomials -------------------------------------------------
    def _lagrange(self):
        """Lagrange basis over the g gate points, per coordinate, built
        once.  Returns (pts, basis) with pts[c][g] the coordinate value
        of gate point g and basis[c][g] its Lagrange polynomial."""
        if self._interp is not None:
            return self._interp
        ring = self._ring
        n, q = ring.n, ring.q
        pts = [[ring.eval_at(gp, c) for gp in self.gate_points]
               for c in range(n)]
        basis = []
        for c in range(n):
            assert len(set(pts[c])) == self.n_gates, \
                "gate points must be distinct in every coordinate"
            row = []
            for i in range(self.n_gates):
                num = [1]
                for j in range(self.n_gates):
                    if j != i:
                        num = poly_mul(num, [-pts[c][j], 1], q)
                den = 1
                for j in range(self.n_gates):
                    if j != i:
                        den = den * (pts[c][i] - pts[c][j]) % q
                    assert den % q, "interpolation difference not a unit"
                row.append(poly_scale(num, pow(den, -1, q), q))
            basis.append(row)
        self._interp = (pts, basis)
        return self._interp

    def selector_polys(self, side, coord):
        """The coefficient vector of every wire's selector polynomial on
        `side` in coordinate `coord`: the interpolation of that wire's
        gate values through the Lagrange basis (degree <= g-1)."""
        pts, basis = self._lagrange()
        out = []
        for k in range(self.n_wires):
            acc = [0] * self.n_gates
            for g in range(self.n_gates):
                cg = self.sel[side][k][g]
                if not cg:
                    continue
                b = basis[coord][g]
                for i, bi in enumerate(b):
                    acc[i] = (acc[i] + cg * bi) % self._ring.q
            out.append(acc)
        return out

    def selector_value_at(self, side, coord, x):
        """v_k / w_k / y_k evaluated at the scalar `x` in coordinate
        `coord` (the public gate-point presentation: a polynomial over
        F_q in the interpolation variable)."""
        q = self._ring.q
        return [sum(c * pow(x, i, q) for i, c in enumerate(co)) % q
                for co in self.selector_polys(side, coord)]

    # -- target polynomial ----------------------------------------------------
    def target(self, coord):
        """T(X) = prod_g (X - r_g) as coefficients over F_q (monic,
        degree g)."""
        pts, _ = self._lagrange()
        t = [1]
        for p in pts[coord]:
            t = poly_mul(t, [-p, 1], self._ring.q)
        return t

    def eval_poly(self, coeffs, coord, x):
        """A polynomial over F_q (in the interpolation variable)
        evaluated at the coordinate value `x`."""
        q = self._ring.q
        return sum(c * pow(x, i, q) for i, c in enumerate(coeffs)) % q

    # -- degree bookkeeping (used to size the CRS power table) ---------------
    def max_quotient_degree(self):
        """deg P <= 2*(g-1) and deg T = g, so a nonzero quotient has
        degree <= g - 2 (and is zero/absent when g <= 2)."""
        return max(self.n_gates - 2, 0)

    def power_degree(self):
        """Highest power of tau the CRS must carry.  An honest quotient
        has degree <= max_quotient_degree() = g - 2.  In zero-knowledge
        mode the blinding adds H'' = dv*W + dw*V + dv*dw*T - dy; with
        deg W, deg V <= g - 1 and deg T = g (monic), deg H'' reaches
        2g - 1, so the table must cover i <= 2g - 1 = deg T + deg V.
        The formula g + (g-2) + 1 evaluates to the same 2g - 1; this
        version states the actual reach instead of relying on the
        arithmetic coincidence."""
        return max(self.max_quotient_degree(), 2 * self.n_gates - 1)


def stage_a_circuit(ring, gate_points):
    """The Stage-A four-gate circuit over R (spec Sec. 5):

        g0: c0 * c0' = d0
        g1: c0 * c1' = w          (w intermediate)
        g2: c1 * c0' = d1 - w
        g3: c1 * c1' = d2

    Wires: 0 the fixed one, 1..4 public inputs, 5..7 public outputs,
    8 the intermediate wire w.  The one wire is fixed to 1, declared
    public, and not used by these multiplicative gates."""
    # Pure product gates.  The fixed one wire (0) encodes LINEAR
    # equalities (a Stage-B feature) and is deliberately kept out of
    # these multiplicative constraints; Stage A proves the ciphertext
    # products only.  w enters the two output forms with OPPOSITE
    # signs (+w on g1, -w on g2), the sign structure the spec requires
    # the wire-level selector aggregation to preserve.
    # wires: 1=c0, 2=c1, 3=c0p, 4=c1p, 5=d0, 6=d1, 7=d2, 8=w
    gates = [
        (LinearForm({1: 1}), LinearForm({3: 1}), LinearForm({5: 1})),
        (LinearForm({1: 1}), LinearForm({4: 1}), LinearForm({8: 1})),
        (LinearForm({2: 1}), LinearForm({3: 1}),
         LinearForm({6: 1, 8: -1})),
        (LinearForm({2: 1}), LinearForm({4: 1}), LinearForm({7: 1})),
    ]
    return Circuit("stage-a-mult",
                   ["one", "c0", "c1", "c0p", "c1p", "d0", "d1", "d2", "w"],
                   public_inputs=[0, 1, 2, 3, 4],
                   public_outputs=[5, 6, 7],
                   gates=gates,
                   gate_points=gate_points,
                   ring=ring)


def three_side_circuit(ring, gate_points):
    """A test circuit whose single intermediate wire appears on all
    THREE sides, so the honest A, B and C contributions are all
    nonzero:

        g0: u * v  = m        (m intermediate)
        g1: m * m  = z        (z public output)

    Wires: 0 one, 1..2 public inputs (u, v), 3 the public output z,
    4 the intermediate wire m."""
    gates = [
        (LinearForm({1: 1}), LinearForm({2: 1}), LinearForm({4: 1})),
        (LinearForm({4: 1}), LinearForm({4: 1}), LinearForm({3: 1})),
    ]
    return Circuit("three-side",
                   ["one", "u", "v", "z", "m"],
                   public_inputs=[0, 1, 2],
                   public_outputs=[3],
                   gates=gates,
                   gate_points=gate_points,
                   ring=ring)