"""digit_bridge_circuit.py -- Stage B.2 (spec Sec. 8): the bridge
between the native coefficient digits of d2 and CRT-slot arithmetic,
implemented on the generic compiler in circuit_qrp.py.

Bridge design (toy-specific, documented tradeoff)
-------------------------------------------------
An element of R has two useful views.  The vector of monomial
coefficients feeds the unsigned digit extraction; the vector of
evaluations at the ordered roots feeds coordinatewise multiplication.
For each of the eight transmitted digit coefficient vectors z_k there
is exactly ONE canonical statement builder path: both ring views are
derived from the same vector with one fixed root ordering,

    D_k = from_coefficients(z_k)     native digit polynomial
    P_k = inverse_CRT(z_k)           so CRT(P_k)[j] == z_k[j]

No second, independently supplied view is ever accepted.  The verifier
does no digit division and no switch replay: it performs deterministic
public-input conversion, validation and the gate equations only.

Constraints (all on the generic Circuit model)
----------------------------------------------
The generic gate model multiplies wire VALUES with the RING product
(negacyclic convolution), so a form coefficient s in front of wire w
contributes s (*) w, not the scalar product.  Every coefficientwise
equality below is therefore expressed with COEFFICIENT-ONLY linear
combinations: each wire is constrained to carry a CONSTANT polynomial
(s, 0, ..., 0) with its constant parked in CRT slot 0, where slot-0
arithmetic is plain coefficientwise arithmetic (slot 0 evaluates at
the root r_0, and negacyclic products with a constant polynomial at
slot 0 do not wrap).  Scalars 1, 2^r and 256^k are constants with
bit_length <= 56 < q, hence canonical in R; a scalar s times a wire w
is expressed through an auxiliary product wire.

  1. Bit conditions:  b_i * (b_i - 1) = 0                  (m gates)
  2. Packed byte equalities:
         P_k = sum_r 2^r * b[8k+r]      coefficientwise    (8 gates)
     so bit i lives in the CRT slots representing coefficient
     positions -- not in monomial coefficients.
  3. Native reconstruction:
         d2 = sum_k 256^k * D_k          coefficientwise   (1 gate)
  4. Canonical bound: MSB-first comparison against the HOST integer q
     (bit extraction never converts q into R, where it would be zero):
         eq = ONE, lt = ZERO
         for i = m-1 .. 0:  constrain p_i = eq_i * b_i
             if bit_i(q):  lt += (eq_i - p_i);  eq = p_i
             else:         eq = eq_i - p_i
         require lt = ONE                                  (m + 1 gates)

Each linear equality is compiled through the fixed ONE wire (the
compiler's add_linear with coefficient-only forms), costing exactly
one multiplication per equality.
"""

from rinocchio.circuit_qrp import Circuit


def _one(ring):
    return (1,) + (0,) * (ring.n - 1)


def _neg_one(ring):
    return (ring.q - 1,) + (0,) * (ring.n - 1)


def _scalar(ring, x):
    """Constant ring element carrying the host scalar x: the native
    constant polynomial (x, 0, ..., 0).  Multiplying a wire value by
    this with the ring product gives the coefficientwise scalar
    product, so linear forms may scale wires with it."""
    return (x % ring.q,) + (0,) * (ring.n - 1)


def _zero(ring):
    return (0,) * ring.n


def _add(ring, f, g):
    return tuple((x + y) % ring.q for x, y in zip(f, g))


def _scale_el(ring, f, c):
    return tuple((x * c) % ring.q for x in f)


def digit_views(ring, z):
    """Both deterministic views of ONE transmitted digit vector z:
    (D, P) with D = from_coefficients(z) and P = inverse_CRT(z).
    Guarantees CRT(P)[j] == z[j] under the ring's fixed root ordering.
    Rejects ambiguous shapes and noncanonical encodings."""
    if len(z) != ring.n:
        raise ValueError("digit vector must have n coefficients")
    if not all(isinstance(v, int) and 0 <= v < ring.q for v in z):
        raise ValueError("noncanonical field element in digit vector")
    d = tuple(z)
    p = ring.lift_crt(tuple(z))
    assert tuple(ring.crt_coords(p)) == tuple(z), "CRT view mismatch"
    return d, p


def build_b2_circuit(ring, m=57, q_host=None, include_reconstruct=False):
    """Compile the Stage B.2 bridge circuit (spec Blocks 2-4).

    Public inputs: the 8 digit vectors z_k (auxiliary inputs to
    verification) plus their two derived views D_k (native) and P_k
    (CRT).  Witnesses: m bit polynomials b_i and m comparison products
    p_i.  With include_reconstruct (and q_host set), the raw d2 wire,
    the native reconstruction equality and the MSB-first comparator
    against q_host are appended.

    Returns (circuit, wires): `wires` maps names to wire ids for tests
    and witness construction."""
    if q_host is not None and not include_reconstruct:
        raise ValueError("q_host requires include_reconstruct")
    if include_reconstruct:
        assert isinstance(q_host, int) and q_host > 0
    c = Circuit(ring, name="b2-digit-bridge")
    one = _one(ring)
    neg_one = _neg_one(ring)
    wires = {"one": 0}
    Z, D, P = [], [], []
    for k in range(8):
        Z.append(c.add_wire("input", f"z{k}"))
    for k in range(8):
        D.append(c.add_wire("input", f"D{k}"))
    for k in range(8):
        P.append(c.add_wire("input", f"P{k}"))
    wires["z"], wires["D"], wires["P"] = tuple(Z), tuple(D), tuple(P)

    # Block 2a: bit conditions b_i * (b_i - 1) = 0 -- each CRT
    # coordinate of b_i is a bit, for every coefficient position.
    B = []
    for i in range(m):
        bw = c.add_wire("witness", f"b{i}")
        B.append(bw)
        # b_i * (b_i - 1) = 0: the output side is the ZERO ring element
        # (b_i appears on both input sides, so the sparse-form dict is
        # built per side and registered directly).
        c.constraints.append((f"bit_{i}", {bw: one},
                              {bw: one, 0: neg_one}, {0: _zero(ring)}))
    wires["b"] = tuple(B)

    # Block 2b: packed byte equalities (P_k - sum_r 2^r b[8k+r]) = 0.
    # The top digit keeps only the bits with index < m.  add_linear
    # requires the form to BE the zero combination, so the bit terms
    # enter negated.
    neg = _neg_one(ring)
    for k in range(8):
        form = {P[k]: one}
        for r in range(8):
            i = 8 * k + r
            if i >= m:
                break
            form[B[i]] = _scalar(ring, ring.q - (1 << r))
        c.add_linear(f"byte_{k}", form)

    wires["d2"] = wires["p"] = None
    if include_reconstruct:
        # D_k public inputs are the NATIVE views of the digit vectors;
        # d2 is the raw tensor output (a public input here -- in the
        # Session-7 composition it is Block 1's intermediate tensor
        # output wire, the same d2 reused for decomposition).
        d2w = c.add_wire("input", "d2")
        wires["d2"] = d2w

        # Block 3: native reconstruction (d2 - sum_k 256^k D_k) = 0
        # (negated digit terms so the form itself is the zero combo).
        form = {d2w: one}
        for k in range(8):
            form[D[k]] = _scalar(ring, ring.q - 256 ** k % ring.q)
        c.add_linear("reconstruct", form)

        # Block 4: MSB-first comparison of every coefficient's unsigned
        # m-bit value against the host integer q.  eq_i is a linear
        # form over the ONE wire and the p wires; eq_0 = ONE.
        Pw = []
        p_by_bit = {}                  # bit index -> wire id
        eq_forms = [{0: one}]          # eq form ENTERING step i
        for i in range(m - 1, -1, -1):
            pw = c.add_wire("witness", f"p{i}")
            Pw.append(pw)
            p_by_bit[i] = pw
            # constrain p_i = eq_i * b_i with the previous eq form
            # (scalar coefficients are lifted to constant ring
            # elements so add_gate only ever sees ring elements)
            c.add_gate(f"cmp_p_{i}",
                       {k: _scalar(ring, v) if isinstance(v, int) else v
                        for k, v in eq_forms[-1].items()},
                       {B[i]: one}, {pw: one})
            if i == 0:
                break
            if (q_host >> i) & 1:
                eq_forms.append({pw: 1})         # eq_{i+1} = p_i
            else:
                # eq_{i+1} = eq_i - p_i: scalar -1 on the new wire;
                # existing entries stay as stored (tuple ring elements
                # or the scalar 1), and 0/1 entries fold to scalars.
                nxt = dict(eq_forms[-1])
                prev = nxt.get(pw, 0)
                if isinstance(prev, int):
                    nxt[pw] = (prev - 1) if prev - 1 != 0 else 0
                else:
                    nxt[pw] = tuple((x - 1) % ring.q for x in prev)
                eq_forms.append(nxt)
        # p wires are indexed BY BIT INDEX (p_by_bit[i] is the product
        # wire for step i), not by allocation order.
        wires["p"] = tuple(p_by_bit[i] for i in range(m))

        # lt accumulates (eq_i - p_i) at every position where bit i of
        # q_host is 1, where eq_i is the form ENTERING step i.
        lt_terms = {0: _zero(ring)}
        for i in range(m - 1, -1, -1):
            if not ((q_host >> i) & 1):
                continue
            eqi = {0: one} if i == m - 1 else dict(eq_forms[m - 1 - i])
            for k, v in eqi.items():
                coeff = _scalar(ring, v) if isinstance(v, int) else v
                cur = lt_terms.get(k, _zero(ring))
                lt_terms[k] = _add(ring, cur, coeff)
            cur = lt_terms.get(p_by_bit[i], _zero(ring))
            lt_terms[p_by_bit[i]] = _add(
                ring, cur, _scalar(ring, ring.q - 1))
        # final condition: lt - ONE = 0
        final = {k: v for k, v in lt_terms.items() if any(v)}
        final[0] = tuple((x - (1 if i == 0 else 0)) % ring.q
                         for i, x in enumerate(final.get(0, _zero(ring))))
        c.add_linear("cmp_final", {k: v for k, v in final.items()
                                   if any(v)})

    return c, wires


def bits_witness(ring, d2_coeffs, m=None):
    """The m bit-polynomial witnesses for a native coefficient vector:
    CRT slot j of b_i carries bit i of coefficient j (inverse CRT of
    each bit vector).  Coefficients must be canonical in [0, q)."""
    if m is None:
        m = (ring.q - 1).bit_length()
    return [ring.lift_crt(tuple((c >> i) & 1 for c in d2_coeffs))
            for i in range(m)]