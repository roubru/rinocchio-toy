"""stage_b_circuit.py -- Session 7: the composed Stage B circuit
(spec Sec. 8 "Build one composed QRP", Blocks 1 + 5 on top of the
Session-6 bridge of digit_bridge_circuit.py).

ONE circuit folds, in wire order (wire 0 stays the fixed one):

  inputs : 1..4   c0, c1, c0p, c1p   the client's retained ciphertexts
           5..20  A_k, B_k           the client's EXPECTED evaluation key
  outputs: 21,22  u0, u1             the returned relinearized pair
           23..30 z_k                the eight auxiliary digit vectors
                                     (auxiliary PUBLIC data, see below)
           31..38 D_k                native views   D_k = coeff(z_k)
           39..46 P_k                CRT views      CRT(P_k) = z_k
  witness: 47..50 w, d0, d1, d2      tensor intermediates (d1 is an
                                     INTERMEDIATE wire here)
           51..107 b_i               bit wires
           108..164 p_i              comparator product wires
           165..172 pb_k, 173..180 pa_k  the digit x key products

Constraint groups (measured 146 gates, matching the spec table):
  Block 1 raw tensor   4  (Stage A's four gates; d0, d1, d2 are
                           INTERMEDIATE wires here and the SAME d2
                           wire feeds the digit gadget below)
  Block 2 byte ranges  57 + 8
  Block 3 reconstruct  1
  Block 4 comparator   57 + 1
  Block 5 switch       16 (D_k*B_k = pb_k, D_k*A_k = pa_k with the
                           NATIVE D_k, never P_k; the key already
                           carries the 256^k weight) + 2 output
                           equalities  u0 - d0 - sum pb = 0,
                           u1 - d1 + sum pa = 0.

Single canonical source (Session 7.5 correction)
------------------------------------------------
`build_stage_b_circuit` is the ONE implementation of the composed
circuit: every group is compiled through the generic ring compiler
(`circuit_qrp.Circuit`), whose linear equalities compile through the
fixed ONE wire as (form + ONE)*ONE = ONE and whose zero-output rows
(the bit conditions) keep ZERO on the output side, so every row --
including the linear equalities -- is an enforced multiplication
gate.
`stage_b_scalar_constraints` no longer re-implements the rows; it
DETERMINISTICALLY COMPILES the canonical circuit into the
scalar-coefficient `nine_wire_circuit` representation via
`ring_to_scalar_gates` (a coefficientwise scalar conversion of the
ring-product forms), and `to_nine_wire_circuit` adapts those gates for
`NineWireSetup`.  The two representations are cross-checked
constraint-for-constraint (gate count and order, wire ids and roles,
the fixed ONE wire, left/right/output forms, every coefficient mod q
and the semantic equality of the linear rows) by the lightweight
equivalence tests in `test_stage_b.py` -- no proof generation needed.

Row-count note: the measured count is 4+57+8+1+57+1+16+2 = 146, the
spec's straightforward total, with the tensor fold d1 = c0*c1' +
c1*c0' - w riding on g2's output form (Stage A's selector-table
trick) so that Block 1 stays at four product gates.  No count is
hardcoded: `measure_stage_b_rows()` reports the measured breakdown and
`build_stage_b_circuit` asserts it.

H degrees of powers: with g gates the per-coordinate selector
polynomials are Lagrange interpolations of gate-point coefficients, so
deg V, deg W <= g-1 and deg P <= 2g-2; deg T = g leaves the honest
quotient H degree <= g-2.  The zero-knowledge blinding H'' = dv*W +
dw*V + dv*dw*T - dy reaches degree (g-1) + g = 2g-1, so the nine-wire
Setup sizes its Power columns from circuit.power_degree()
= max(g-2, 2g-1) = 2g-1 (never hardcoded).

Auxiliary public data (explicit tradeoff, spec Sec. 8): the eight
transmitted digit vectors z_k are PUBLIC INPUTS to verification.  Both
ring views D_k and P_k are DERIVED from the same z_k by one canonical
builder (digit_bridge_circuit.digit_views) -- the verifier never
accepts two independent views and performs no digit division and no
switch replay.  This exposes information equivalent to the raw d2
component; the setting is non-ZK and d2 is a deterministic function of
the public inputs.  The interface therefore includes auxiliary data:
the server does NOT send only a pair plus nine encodings.  This bridge
is a toy-specific design choice.
"""

from rinocchio.circuit_qrp import Circuit
from rinocchio.digit_bridge_circuit import _neg_one, _one, _scalar, _zero

# Wire layout (m = 57 for the Demo 3 modulus; wire 0 stays the ONE):
#   0        ONE (fixed public input)
#   1..4     c0, c1, c0p, c1p          retained ciphertexts
#   5..20    A_0, B_0, ..., A_7, B_7   expected evaluation key
#   21,22    u0, u1                    returned pair (public outputs)
#   23..30   z_0..z_7                  auxiliary digit vectors
#   31..38   D_0..D_7                  native views of z_k
#   39..46   P_0..P_7                  CRT views of z_k
#   47..50   w, d0, d1, d2             tensor intermediates
#   51..107  b_0..b_56                 bit witnesses
#   108..164 p_0..p_56                 comparator product witnesses
#   165..172 pb_0..pb_7                digit x B_k products
#   173..180 pa_0..pa_7                digit x A_k products
W_ONE = 0
W_C0, W_C1, W_C0P, W_C1P = 1, 2, 3, 4
W_EV = 5                       # A_k at W_EV+2k, B_k at W_EV+2k+1
W_EV_END = W_EV + 16           # 21
W_U0, W_U1 = 21, 22
W_Z0, W_D0, W_P0 = 23, 31, 39
W_W, W_D0T, W_D1T, W_D2T = 47, 48, 49, 50
W_B = 51
W_P = 108
W_PB = 165
W_PA = 173
N_WIRES = 181                  # indices 0..180 inclusive, m = 57


def wire_index_lists(m=57, q_host=None):
    """The Stage B wire layout as an index map (wire 0 = fixed ONE).
    `q_host` is the host integer the comparator uses; it does not change
    the layout, only the constraint forms."""
    if q_host is None:
        q_host = (1 << (m - 1)) + 1   # placeholder; real use passes q
    return {
        "one": W_ONE,
        "inputs": [W_C0, W_C1, W_C0P, W_C1P]
                  + [W_EV + 2 * k for k in range(8)]
                  + [W_EV + 2 * k + 1 for k in range(8)],
        "u": [W_U0, W_U1],
        "z": [W_Z0 + k for k in range(8)],
        "D": [W_D0 + k for k in range(8)],
        "P": [W_P0 + k for k in range(8)],
        "w": W_W, "d0": W_D0T, "d1": W_D1T, "d2": W_D2T,
        "b": [W_B + i for i in range(m)],
        "p": [W_P + i for i in range(m)],
        "pb": [W_PB + k for k in range(8)],
        "pa": [W_PA + k for k in range(8)],
    }


def stage_b_wires_map(circuit):
    """Name -> wire id map from a compiled circuit (test/witness use)."""
    names = {}
    for k, name in enumerate(circuit.wire_names):
        base = name.split("[")[0]
        names.setdefault(base, []).append(k)
    return names


def _stage_b_row_groups():
    """Expected per-group row counts for the composed circuit: the
    spec's straightforward total of 146 rows (4+57+8+1+57+1+16+2),
    with the tensor fold riding on g2's output form."""
    return {"tensor": 4, "bit": 57, "byte": 8, "reconstruct": 1,
            "cmp_prefix": 57, "cmp_final": 1, "digit_key": 16,
            "output_eq": 2}


def build_stage_b_circuit(ring, m=57, q_host=None):
    """Compile the FULL Stage B circuit (Blocks 1-5, spec Sec. 8).

    Returns (circuit, wires) with `wires` the name -> wire id / index
    map for witness construction and tests.  `q_host` is the host
    integer the MSB-first comparator compares against (Demo 3: the BGV
    ciphertext modulus q itself, whose 57-bit canonical residues the
    digit gadget bounds); it must satisfy (q_host-1).bit_length() == m.
    """
    if q_host is None:
        raise ValueError("q_host is required (comparator bound)")
    assert isinstance(q_host, int) and (q_host - 1).bit_length() == m
    ix = wire_index_lists(m)
    one = _one(ring)
    neg_one = _neg_one(ring)
    # Allocate every wire up front so the ids match wire_index_lists.
    c = Circuit(ring, name="stage-b-relinearization")
    # Wire 0 is the fixed ONE wire, already allocated by Circuit.__init__.
    for name in ("c0", "c1", "c0p", "c1p"):
        c.add_wire("input", name)
    for k in range(8):
        c.add_wire("input", f"A[{k}]")
        c.add_wire("input", f"B[{k}]")
    for name in ("u0", "u1"):
        c.add_wire("output", name)
    for k in range(8):
        c.add_wire("input", f"z[{k}]")
    for k in range(8):
        c.add_wire("input", f"D[{k}]")
    for k in range(8):
        c.add_wire("input", f"P[{k}]")
    for name in ("w", "d0", "d1", "d2"):
        c.add_wire("witness", name)
    for i in range(m):
        c.add_wire("witness", f"b[{i}]")
    for i in range(m):
        c.add_wire("witness", f"p[{i}]")
    for k in range(8):
        c.add_wire("witness", f"pb[{k}]")
    for k in range(8):
        c.add_wire("witness", f"pa[{k}]")
    # The layout is fixed for the Demo 3 modulus (m = 57); wire_index_
    # lists encodes those constants, so reject any other m outright.
    if m != 57:
        raise ValueError("this layout supports m = 57 only")
    assert c.n_wires == N_WIRES, f"wire layout drift: {c.n_wires}"
    # Cross-check the fixed layout against the allocator itself.
    checks = {
        "ONE": [W_ONE],
        "c0": [W_C0], "c1": [W_C1], "c0p": [W_C0P], "c1p": [W_C1P],
        "u0": [W_U0], "u1": [W_U1],
        "w": [W_W], "d0": [W_D0T], "d1": [W_D1T], "d2": [W_D2T],
    }
    for k in range(8):
        checks[f"A[{k}]"] = [W_EV + 2 * k]
        checks[f"B[{k}]"] = [W_EV + 2 * k + 1]
        checks[f"z[{k}]"] = [W_Z0 + k]
        checks[f"D[{k}]"] = [W_D0 + k]
        checks[f"P[{k}]"] = [W_P0 + k]
        checks[f"pb[{k}]"] = [W_PB + k]
        checks[f"pa[{k}]"] = [W_PA + k]
    for i in range(m):
        checks[f"b[{i}]"] = [W_B + i]
        checks[f"p[{i}]"] = [W_P + i]
    for key, want in checks.items():
        assert c.wire_names[want[0]] == key, f"wire drift: {key}"

    wires = dict(ix)
    wires["A"] = [W_EV + 2 * k for k in range(8)]
    wires["B"] = [W_EV + 2 * k + 1 for k in range(8)]
    wires["c0"], wires["c1"], wires["c0p"], wires["c1p"] = \
        ix["inputs"][:4]
    c0, c1, c0p, c1p = wires["c0"], wires["c1"], wires["c0p"], \
        wires["c1p"]
    w, d0, d1, d2 = ix["w"], ix["d0"], ix["d1"], ix["d2"]
    u0, u1 = ix["u"]
    B = ix["b"]
    Pw = ix["p"]

    # -- Block 1: raw tensor (Stage A's four gates).  d0, d1, d2 are
    #    INTERMEDIATE wires here; the fold d1 = c0*c1' + c1*c0' - w
    #    rides on g2's output form (Stage A's selector-table trick),
    #    which is why no extra linear row is spent on it.
    c.add_gate("g0_d0", {c0: one}, {c0p: one}, {d0: one})
    c.add_gate("g1_w", {c0: one}, {c1p: one}, {w: one})
    c.add_gate("g2_d1", {c1: one}, {c0p: one},
               {d1: one, w: neg_one})
    c.add_gate("g3_d2", {c1: one}, {c1p: one}, {d2: one})

    # -- Block 2a: bit conditions b_i * (b_i - 1) = 0.  Registered
    #    directly as a zero-output equality row: the ONE wire may NOT
    #    appear on the output side here (the right side is genuinely
    #    ZERO, not ONE).
    for i in range(m):
        bw = B[i]
        c.constraints.append((f"bit_{i}", {bw: one},
                              {bw: one, 0: neg_one}, {0: _zero(ring)}))

    # -- Block 2b: packed byte equalities P_k = sum_r 2^r b[8k+r].
    for k in range(8):
        form = {ix["P"][k]: one}
        for r in range(8):
            i = 8 * k + r
            if i >= m:
                break
            form[B[i]] = _scalar(ring, ring.q - (1 << r))
        c.add_linear(f"byte_{k}", form)

    # -- Block 3: native reconstruction d2 = sum_k 256^k D_k, using the
    #    SAME d2 wire as Block 1's tensor output.
    form = {d2: one}
    for k in range(8):
        form[ix["D"][k]] = _scalar(ring, ring.q - 256 ** k % ring.q)
    c.add_linear("reconstruct", form)

    # -- Block 4: MSB-first comparison of every coefficient's unsigned
    #    m-bit value against the HOST integer q_host (never converted
    #    into R, where it would be zero).  eq_i is a linear form over
    #    the ONE wire and the p wires; eq_{m-1} = ONE and the honest
    #    value evolves by the Section-8 recurrence
    #        if bit_i(q_host):  eq = p_i   else  eq = eq_i - p_i.
    def _add(f, g):
        return tuple((x + y) % ring.q for x, y in zip(f, g))

    eq_form = {0: one}                  # form ENTERING step i
    lt_terms = {}
    for i in range(m - 1, -1, -1):
        c.add_gate(f"cmp_p_{i}", eq_form, {B[i]: one}, {Pw[i]: one})
        if (q_host >> i) & 1:
            # lt += (eq_i - p_i);  eq_{i-1} = p_i
            for k, v in eq_form.items():
                lt_terms[k] = _add(lt_terms.get(k, _zero(ring)), v)
            lt_terms[Pw[i]] = _add(lt_terms.get(Pw[i], _zero(ring)),
                                   _neg_one(ring))
            eq_form = {Pw[i]: one}
        else:
            # eq_{i-1} = eq_i - p_i
            nxt = dict(eq_form)
            prev = nxt.get(Pw[i])
            nxt[Pw[i]] = tuple((x - 1) % ring.q for x in prev) \
                if prev is not None else _neg_one(ring)
            eq_form = nxt
    # The lt form equals ONE exactly when every native coefficient is
    # < q_host; the row asserts lt - ONE = 0 (always emitted: a fold
    # exploiting the parity of q_host's low bit would silently weaken
    # the bound for other moduli).
    lt_terms[0] = _add(lt_terms.get(0, _zero(ring)), _neg_one(ring))
    c.add_linear("cmp_final", {k: v for k, v in lt_terms.items()
                               if any(v)})

    # -- Block 5: switch under the expected evaluation key.  Native
    #    D_k (never P_k) times the key pair; the key already carries
    #    the 256^k weight.  The two output equalities bind u0, u1 to
    #    the actual returned pair.
    for k in range(8):
        c.add_gate(f"pb_{k}", {wires["D"][k]: one}, {wires["B"][k]: one},
                   {wires["pb"][k]: one})
        c.add_gate(f"pa_{k}", {wires["D"][k]: one}, {wires["A"][k]: one},
                   {wires["pa"][k]: one})
    form = {u0: one, d0: _scalar(ring, ring.q - 1)}
    for k in range(8):
        form[ix["pb"][k]] = _scalar(ring, ring.q - 1)
    c.add_linear("out_u0", form)
    form = {u1: one, d1: _scalar(ring, ring.q - 1)}
    for k in range(8):
        form[ix["pa"][k]] = one
    c.add_linear("out_u1", form)

    total, groups = measure_stage_b_rows(c)
    assert groups == _stage_b_row_groups(), \
        f"Stage B row breakdown drift: {total} rows {groups}"
    return c, wires


def _scalarize_form(form, ring, wire_names):
    """One ring-product form dict (wire -> ring element) into a
    coefficientwise scalar form (wire -> int mod q).

    Every Stage B coefficient is a constant ring element (x, 0, ...,
    0) or the ring ONE wire's identity (1, 0, ..., 0), whose slot-0
    coefficient IS its value; the wire-level scalar contribution of
    (wire, coefficient) under the ring product is therefore exactly
    coefficient[0] mod q.  The wire-0 (ONE) wire carries the value 1
    itself, so its contribution is the coefficient itself -- including
    the compiler's built-in +ONE, which the scalar engine's public one
    wire supplies at value 1 exactly as the ring engine's does.  Any
    nonzero non-constant coefficient would NOT reduce to its slot-0
    entry under the negacyclic product and is rejected: the conversion
    must stay semantics-preserving."""
    out = {}
    for k, coeff in form.items():
        if all(x == 0 for x in coeff[1:]):
            v = coeff[0] % ring.q
            if v:
                out[k] = v
            continue
        raise ValueError(f"non-constant coefficient on wire {k}: the "
                         "scalar compilation is only defined for "
                         "constant-polynomial ring coefficients")
    return out


def ring_to_scalar_gates(circuit):
    """Deterministically compile a `circuit_qrp.Circuit` (ring-product
    linear forms) into the scalar-coefficient gate triples
    (name, L, R, O) consumed by `to_nine_wire_circuit` /
    `nine_wire_circuit.Circuit`: each form coefficient's contribution is
    its slot-0 scalar (see `_scalarize_form`).  This is the ONE
    conversion path from the canonical ring circuit to the engine
    representation; no hand-maintained second implementation exists."""
    names = circuit.wire_names
    gates = []
    for name, left, right, out in circuit.constraints:
        gates.append((name,
                      _scalarize_form(left, circuit.ring, names),
                      _scalarize_form(right, circuit.ring, names),
                      _scalarize_form(out, circuit.ring, names)))
    return gates


def stage_b_scalar_constraints(ring, m=57, q_host=None):
    """The composed Stage B constraints in the scalar-coefficient
    description the nine-wire engine consumes, DERIVED from the
    canonical ring circuit (`build_stage_b_circuit`) by the
    deterministic conversion `ring_to_scalar_gates` -- there is no
    second hand-written implementation of the same rows.  Returns
    (gates, wires) with gates the (name, L, R, O) triples of
    (wire -> int-coeff) dicts.

    The ring circuit and this compiled description are cross-checked
    constraint-for-constraint (gate count and order, wire ids and
    roles, the fixed ONE wire, left/right/output forms and every
    coefficient mod q) by the lightweight equivalence tests in
    `test_stage_b.py`, so the two cannot drift silently."""
    circuit, _wires = build_stage_b_circuit(ring, m=m, q_host=q_host)
    gates = ring_to_scalar_gates(circuit)
    assert len(gates) == circuit.gate_count()
    return gates, wire_index_lists(m)


def to_nine_wire_circuit(ring, gates, m=57):
    """Adapt the scalar Stage B constraints to the nine_wire_circuit
    interface the generic engine (NineWireSetup/Prover/Session) uses:
    gates are (left, right, output) LinearForm triples, wire 0 the fixed
    one, all inputs public, only the returned pair (u0, u1) a public
    output.  The auxiliary digit vectors and their views stay PUBLIC
    INPUTS (auxiliary public data); every other wire is intermediate."""
    from rinocchio.nine_wire_circuit import Circuit as NW9Circuit, LinearForm
    ix = wire_index_lists(m)
    pub_in = [0] + ix["inputs"] + ix["z"] + ix["D"] + ix["P"]
    gates9 = [(LinearForm(dict(l)), LinearForm(dict(r)),
               LinearForm(dict(o))) for _n, l, r, o in gates]
    wire_names = [f"stage_b[{k}]" for k in range(N_WIRES)]
    return NW9Circuit(
        "stage-b-relinearization", wire_names, pub_in, ix["u"],
        gates9, None, ring)


def measure_stage_b_rows(circuit):
    """Measured row count with the per-group breakdown (never hardcode
    the literal; use this to diagnose omissions)."""
    groups = {}
    for name, _l, _r, _o in circuit.constraints:
        g = ("tensor" if name.startswith(("g0_", "g1_", "g2_", "g3_"))
             else "bit" if name.startswith("bit_")
             else "byte" if name.startswith("byte_")
             else "reconstruct" if name == "reconstruct"
             else "cmp_prefix" if name.startswith("cmp_p_")
             else "cmp_final" if name == "cmp_final"
             else "digit_key" if name.startswith(("pb_", "pa_"))
             else "output_eq" if name.startswith("out_")
             else "other:" + name)
        groups[g] = groups.get(g, 0) + 1
    return circuit.gate_count(), groups


# ---------------------------------------------------------------------------
# The server entry point (spec Sec. 8 / Session 7 item 5)
# ---------------------------------------------------------------------------

class StageBServer:
    """Keyless server for ONE Stage B instance.

    Holds ONLY the public proving package, the client's retained input
    ciphertexts and the expected evaluation key -- never a BGV secret
    and never the QRP secret material.  `response()` returns exactly
    the pair (u0, u1), the eight auxiliary digit coefficient vectors
    z_k -- labelled AUXILIARY PUBLIC DATA: they expose information
    equivalent to the raw d2 component, the setting is non-ZK and d2 is
    a deterministic function of the public inputs -- and ONE nine-element
    proof.  Bit wires, raw tensor components (w, d0, d1, d2) and the
    digit x key product wires (pb_k, pa_k) stay INTERNAL witnesses and
    are never transmitted.
    """

    def __init__(self, proving_key, ring, ct, ctp, evk):
        from rinocchio.nine_wire_proof import NineWireProver
        self.pk = proving_key
        self.ring = ring
        self.ct = tuple(tuple(x) for x in ct)
        self.ctp = tuple(tuple(x) for x in ctp)
        self.evk = tuple((tuple(a), tuple(b)) for a, b in evk)
        if len(self.evk) != 8:
            raise ValueError("expected evaluation key: 8 slot pairs")
        self.prover = NineWireProver(proving_key)

    # -- the traced evaluation (witness source) -------------------------------
    def traced_evaluation(self):
        """Reproduce the public evaluator's computation in order and
        record every intermediate needed as witness: the raw tensor
        triple (w from the g1 product), the unsigned base-256 digit
        decomposition, both derived views per digit (ONE canonical
        builder), the bit and comparator wires from the Section-8
        recurrence over the NATIVE d2 coefficients (the same scalar
        path encoding_bgv uses), the digit x key products with the
        NATIVE D_k and the returned pair.  PUBLIC routines only."""
        from rinocchio.encoding_bgv import BGVEncryption, _decompose_coeffs
        from rinocchio.digit_bridge_circuit import digit_views
        ring, q, n = self.ring, self.ring.q, self.ring.n
        d0, d1, d2 = BGVEncryption.tensor_product(
            self.ct, self.ctp, n, q)
        w = ring.mul(self.ct[0], self.ctp[1])          # g1 witness
        digs = _decompose_coeffs(d2, n, q, 8)
        views = [digit_views(ring, z) for z in digs]
        # Bit + comparator witnesses in the ring semantics the composed
        # rows enforce (Session 6): CRT slot j of b_i carries bit i of
        # native coefficient j; each p_i wire is the RING product
        # eq_i * b_i with the prefix-equality element evolving by the
        # Section-8 recurrence.
        m = (q - 1).bit_length()
        coeffs = tuple(x % q for x in d2)
        bw = [ring.lift_crt(tuple((c >> i) & 1 for c in coeffs))
              for i in range(m)]
        pw = [None] * m
        eq_el = _one(ring)
        for i in range(m - 1, -1, -1):
            p = ring.mul(eq_el, bw[i])
            pw[i] = p
            if (q >> i) & 1:
                eq_el = p
            else:
                eq_el = tuple((x - y) % q for x, y in zip(eq_el, p))
        # digit x key products with the NATIVE D_k
        pb, pa = [], []
        for k in range(8):
            D = views[k][0]
            pb.append(ring.mul(D, self.evk[k][1]))
            pa.append(ring.mul(D, self.evk[k][0]))
        u0, u1 = BGVEncryption.relin_switch(
            d0, d1, d2, self.evk, n, q, 8)
        return {"d0": d0, "d1": d1, "d2": d2, "w": w, "z": digs,
                "views": views, "b": bw, "p": pw, "pb": pb, "pa": pa,
                "u": (u0, u1)}

    # -- public statement and proof -------------------------------------------
    def wire_statement(self, trace):
        """Map the trace onto the public wires (fixed one wire = 1,
        retained ciphertexts, expected key, returned pair and the
        auxiliary digit vectors with both derived views)."""
        ring = self.ring
        one = _one(ring)
        st = {W_ONE: one}
        for wid, el in zip((W_C0, W_C1, W_C0P, W_C1P),
                           (*self.ct, *self.ctp)):
            st[wid] = tuple(el)
        for k in range(8):
            st[W_EV + 2 * k] = tuple(self.evk[k][0])
            st[W_EV + 2 * k + 1] = tuple(self.evk[k][1])
        st[W_U0], st[W_U1] = tuple(trace["u"][0]), tuple(trace["u"][1])
        for k in range(8):
            st[W_Z0 + k] = tuple(trace["z"][k])
            st[W_D0 + k] = tuple(trace["views"][k][0])
            st[W_P0 + k] = tuple(trace["views"][k][1])
        return st

    def witness(self, trace):
        """The intermediate witness wires from the actual trace."""
        ix = wire_index_lists()
        wit = {ix["w"]: trace["w"], ix["d0"]: trace["d0"],
               ix["d1"]: trace["d1"], ix["d2"]: trace["d2"]}
        for i, b in enumerate(trace["b"]):
            wit[ix["b"][i]] = b
        for i, p in enumerate(trace["p"]):
            wit[ix["p"][i]] = p
        for k in range(8):
            wit[ix["pb"][k]] = trace["pb"][k]
            wit[ix["pa"][k]] = trace["pa"][k]
        return wit

    def response(self, with_trace=False):
        """The exact server output: (pair, eight auxiliary digit
        vectors, proof).  Proof construction checks the whole wire
        assignment against every gate row first.

        ONE traced evaluation feeds the statement, the witness and the
        proof; `traced_evaluation` runs exactly once per response.
        `with_trace=True` additionally returns the same trace under
        the key "trace" (in-memory only, for diagnostics such as
        `wire_statement`; nothing in a response dict is serialized as
        wire data and no witness material ever appears here)."""
        trace = self.traced_evaluation()
        st = self.wire_statement(trace)
        proof = self.prover.build_proof(st, self.witness(trace))
        out = {"u": trace["u"], "z": trace["z"], "proof": proof}
        if with_trace:
            out["trace"] = trace
        return out


def open_stage_b_session(vkey, ring, ct, ctp, evk, u, z):
    """Client-side designated-verifier session bound to the Stage B
    statement built from the retained ciphertexts, the EXPECTED
    evaluation key, the returned pair and the auxiliary digit vectors
    (both views derived by the canonical builder).  Returns a
    NineWireSession; call .verify(proof).  No switch replay, no d2
    reconstruction, no digit division."""
    from rinocchio.digit_bridge_circuit import digit_views
    st = {W_ONE: _one(ring)}
    for wid, el in zip((W_C0, W_C1, W_C0P, W_C1P), (*ct, *ctp)):
        st[wid] = tuple(el)
    for k in range(8):
        st[W_EV + 2 * k] = tuple(evk[k][0])
        st[W_EV + 2 * k + 1] = tuple(evk[k][1])
    st[W_U0], st[W_U1] = tuple(u[0]), tuple(u[1])
    for k in range(8):
        zc = tuple(z[k])
        D, P = digit_views(ring, zc)
        st[W_Z0 + k] = zc
        st[W_D0 + k] = D
        st[W_P0 + k] = P
    return vkey.open(st)