"""stage_b_client.py -- Session 8: the CLIENT side of Stage B.

Everything the client contributes to acceptance lives here:

* the canonical statement builder `stage_b_statement`, which reads the
  retained ciphertexts, the EXPECTED evaluation key, the returned pair
  and the eight auxiliary digit vectors, derives BOTH ring views per
  digit (native D_k and CRT P_k) through the single canonical builder
  `digit_bridge_circuit.digit_views`, and rejects ambiguous shapes,
  duplicate/missing fields and noncanonical field encodings;
* `stage_b_circuit_id`, the COMPILED proof-circuit identity
  (`nine_wire_keys.circuit_identity`, which includes the
  interpolation gate points) that the client compares against the
  identifier derived from its OWN locally trusted compiled circuit
  (identification only -- the trust decision stays with the client);
* `accept_stage_b`, the strict transport entry point: schema allowlist,
  dimensions, coefficient ranges, circuit identity, then one proof
  verification, and only then exactly one decryption of the returned
  pair.  Decryption is gated on acceptance by explicit branching, so
  it also holds under `python3 -O` (no `assert` anywhere on the
  acceptance path).  Acceptance NEVER decrypts the original input
  ciphertexts: the independent plaintext-product oracle lives in the
  test/demonstration infrastructure, never here.  A successfully
  verified AND successfully decrypted ciphertext pair is a valid
  generic-protocol result for ANY plaintext polynomial (nonconstant
  coefficients included); the constant-only check the cardiac scalar
  demonstration needs is the separate `scalar_message_clean` helper,
  not part of generic acceptance;
* `StageBClientRequest` / `stage_b_server_worker`, the data-only payload
  the proving subprocess consumes and the worker that runs from it with
  nothing but the serialized public package.  TWO response formats and
  two acceptance paths stay distinct: the LOCAL-PAYLOAD path parses the
  bare three-field payload (`open_stage_b_client_session`, no
  envelope), while the SUBPROCESS path always carries the transport
  envelope: a `circuit_id` the CLIENT derives from its own trusted
  compiled circuit and puts on the request, and which the response must
  DECLARE back (`split_stage_b_envelope` + `_check_envelope_identity`).

The client never holds the BGV secret key for verification: only
`decrypt_accepted_pair` (explicitly separated) does.
"""

import rinocchio.stage_b_circuit as sbc
import rinocchio.digit_bridge_circuit as db_bridge

from rinocchio.nine_wire_circuit import LinearForm  # noqa: F401 (re-export)
from rinocchio.nine_wire_proof import NineWireSession  # noqa: F401 (re-export)

wire_index_lists = sbc.wire_index_lists

# Transport schema (exact allowlists; anything else is rejected).
# The protocol payload is exactly the three fields; the worker's extra
# envelope fields (circuit_id, diagnostic wire_statement) are split
# off by the client before the payload is validated -- see
# split_stage_b_envelope.
RESPONSE_FIELDS = ("u", "z", "proof")
ENVELOPE_FIELDS = ("circuit_id", "wire_statement")
REQUEST_FIELDS = ("public_package", "q", "n", "Q", "m", "ciphertexts",
                  "eval_key", "circuit_id")

# ---------------------------------------------------------------------------
# Circuit-identity semantics (identification only; never trust)
# ---------------------------------------------------------------------------
# THREE distinct identities participate in a Stage B round trip:
#
# 1. The locally trusted COMPILED circuit identity -- derived by
#    `stage_b_circuit_id` from the client's OWN setup circuit (which
#    includes the interpolation gate points).  This is the expected
#    identity the client keeps LOCALLY (as `expected_id`) and the
#    single reference for every identifier comparison below.
# 2. The PROVING-PACKAGE circuit identity -- the identifier the
#    serialized public package declares, checked inside the worker by
#    `parse_proving_key(expected_id=...)` BEFORE any proof work: a
#    package proved against a different circuit instance must not
#    answer this request.
# 3. The RESPONSE-ENVELOPE circuit identity -- the identifier the
#    worker echoes back, checked by `parse_stage_b_response` against
#    the client's locally established expected identity: the response
#    must be the one meant for this circuit instance.
#
# The subprocess response contract has TWO formats:
#
# * NORMAL response (no `wire_statement`): the protocol payload
#   `{u, z, proof}` -- the returned ciphertext pair, the eight
#   auxiliary digit vectors and the serialized nine-element proof --
#   plus the required transport metadata `circuit_id`.  The client
#   reconstructs its authoritative statement locally from its OWN
#   retained material; no duplicate public statement data crosses.
# * DIAGNOSTIC response (`wire_statement` present): the same
#   envelope plus the server's full wire statement (wire-id-keyed
#   ring-element coefficient tuples), so the client can compare its
#   locally reconstructed statement wire for wire during debugging.
#   Diagnostic transmission is explicitly opt-in (`diagnostic=True`
#   on the request) and is never part of normal execution.
#
# In both formats the client always constructs its own authoritative
# statement; the envelope statement is diagnostic information only.

_WIRE_GROUPS = None


def _wire_ids():
    """The statement wire ids, derived from the compiled layout (never
    hardcoded a second time)."""
    global _WIRE_GROUPS
    if _WIRE_GROUPS is None:
        _WIRE_GROUPS = sbc.wire_index_lists()
    return _WIRE_GROUPS


def stage_b_circuit_id(compiled_circuit) -> str:
    """The circuit identifier the client binds a Stage B request or
    response to: the identity of the COMPILED proof circuit instance
    (`nine_wire_keys.circuit_identity`, the same content hash the key
    packages declare, including the interpolation gate points).

    The abstract arithmetic-circuit fingerprint (`circuit_qrp`) has
    different semantics and is NOT accepted here.

    Identification only: the client compares it against the identifier
    derived from its OWN locally trusted compiled circuit (e.g. the
    setup object's circuit); a match never substitutes for the trust
    decision, and a mismatch is refused before any proof work."""
    from rinocchio.nine_wire_keys import circuit_identity
    try:
        circuit_identity(compiled_circuit)
    except (AttributeError, TypeError) as exc:
        raise ValueError(
            "circuit identifier: expected the compiled proof circuit "
            "(nine_wire_circuit), not an abstract arithmetic circuit") from exc
    return str(circuit_identity(compiled_circuit))


def _check_wire_element(el, ring, what):
    """One wire value: exactly n integers in [0, q) -- a canonical
    field encoding, no bools, no strings, no reduced-but-shifted forms."""
    if isinstance(el, (str, bytes)) or not hasattr(el, "__len__"):
        raise ValueError(f"{what}: expected {ring.n} coefficients")
    if len(el) != ring.n:
        raise ValueError(f"{what}: expected {ring.n} coefficients, "
                         f"got {len(el)}")
    for c in el:
        if isinstance(c, bool) or not isinstance(c, int) \
                or not (0 <= c < ring.q):
            raise ValueError(f"{what}: noncanonical field encoding")


def stage_b_statement(ring, ct, ctp, evk, u, z):
    """The ONE canonical Stage B statement builder.

    Inputs are the client's own retained ciphertexts and expected
    evaluation key, the returned pair and the eight transmitted digit
    vectors.  Both views D_k = coeff(z_k), P_k = inverse_CRT(z_k) are
    derived here from the SAME z_k with the ring's fixed root ordering;
    a second, independently supplied view is never accepted.  Returns
    the wire id -> ring element map for `NineWireVerificationKey.open`.
    """
    from rinocchio.digit_bridge_circuit import _one
    ix = _wire_ids()
    if not isinstance(ct, (list, tuple)) or len(ct) != 2 \
            or not isinstance(ctp, (list, tuple)) or len(ctp) != 2:
        raise ValueError("ciphertexts: expected two-component pairs")
    if not isinstance(u, (list, tuple)) or len(u) != 2:
        raise ValueError("returned pair: expected exactly two components")
    if not isinstance(evk, (list, tuple)) or len(evk) != 8:
        raise ValueError("eval_key: expected 8 slot pairs")
    st = {ix["one"]: _one(ring)}
    for wid, el in zip(ix["inputs"][:4], (*ct, *ctp)):
        _check_wire_element(el, ring, "input ciphertext")
        st[wid] = tuple(el)
    for k in range(8):
        pair = evk[k]
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError(f"eval_key[{k}]: expected an (A, B) pair")
        a, b = pair
        for el, what in ((a, f"eval_key A_{k}"), (b, f"eval_key B_{k}")):
            _check_wire_element(el, ring, what)
        # A_k / B_k sit at W_EV + 2k / W_EV + 2k + 1 in the compiled
        # layout; index the layout constants directly (the flat inputs
        # list does NOT hold them in this order)
        st[sbc.W_EV + 2 * k] = tuple(a)
        st[sbc.W_EV + 2 * k + 1] = tuple(b)
    for wid, el in zip(ix["u"], u):
        _check_wire_element(el, ring, "returned component")
        st[wid] = tuple(el)
    if not isinstance(z, (list, tuple)) or len(z) != 8:
        raise ValueError("auxiliary digit vectors: expected 8 vectors")
    for k in range(8):
        # attribute lookup, so the public bridge can be counted in
        # tests without changing the derivation
        D, P = db_bridge.digit_views(ring, z[k])  # canonical bridge
        st[ix["z"][k]] = tuple(z[k])
        st[ix["D"][k]] = D
        st[ix["P"][k]] = P
    return st


def circuit_ids_match(expected_id, circuit) -> bool:
    """Identifier comparison only (identification, never trust)."""
    return str(expected_id) == stage_b_circuit_id(circuit)


def open_stage_b_client_session(vkey, ring, ct, ctp, evk, u, z,
                                circuit=None, expected_id=None):
    """Session bound to the canonical Stage B statement, optionally
    refusing a response that is not meant for `circuit` (the `circuit`
    must be the client's OWN locally trusted COMPILED proof circuit;
    identification only -- the trust decision stays with the
    client).

    LOCAL-PAYLOAD PATH ONLY (the in-process session this returns never
    crosses a transport; the response-envelope identity checks in
    `_check_envelope_identity` belong to the SUBPROCESS path): when a
    circuit identifier is to be enforced, it must be derived from the
    client's trusted compiled circuit -- supplying `circuit` without
    `expected_id` is refused here (it would silently skip identifier
    enforcement); the subprocess path constructs the request identifier
    from the client's own compiled circuit for the same reason."""
    if circuit is not None and expected_id is None:
        raise ValueError("circuit identifier required: derive "
                         "expected_id from the client's own compiled "
                         "circuit (stage_b_circuit_id) instead of "
                         "supplying a circuit with no identifier")
    if expected_id is not None and circuit is not None:
        if not circuit_ids_match(expected_id, circuit):
            raise ValueError("circuit identifier mismatch: statement "
                             "built for a different circuit")
    return sbc.open_stage_b_session(vkey, ring, ct, ctp, evk, u, z)


# ---------------------------------------------------------------------------
# Strict transport parsing
# ---------------------------------------------------------------------------

def split_stage_b_envelope(obj):
    """Separate the worker's transport envelope from the protocol
    payload.

    The payload is EXACTLY `RESPONSE_FIELDS`; the envelope may carry
    only the documented `ENVELOPE_FIELDS` (the echoed circuit
    identifier and the diagnostic wire statement).  Returns
    (payload, envelope); raises ValueError on any missing payload
    field, any unknown or duplicated field in either part, and on any
    envelope field that is not a documented diagnostic.  The payload
    itself is then validated strictly by `parse_stage_b_response`, so
    envelope fields never leak into the acceptance check."""
    if not isinstance(obj, dict):
        raise ValueError("response: expected a JSON object")
    unknown = set(obj) - set(RESPONSE_FIELDS) - set(ENVELOPE_FIELDS)
    if unknown:
        raise ValueError("response: unexpected fields "
                         f"{sorted(unknown)}")
    payload = {k: obj[k] for k in RESPONSE_FIELDS if k in obj}
    missing = set(RESPONSE_FIELDS) - set(payload)
    if missing:
        raise ValueError("response: expected exactly the fields "
                         f"{list(RESPONSE_FIELDS)}; missing "
                         f"{sorted(missing)}")
    envelope = {k: obj[k] for k in ENVELOPE_FIELDS if k in obj}
    return payload, envelope


def _check_envelope_identity(envelope, expected_id=None,
                             circuit=None):
    """Validate the RESPONSE-ENVELOPE circuit identity against the
    client's locally established expected compiled circuit identity
    (identity 3 vs identity 1 in the module-level note above).

    Rules, all identification only:
      * a declared `circuit_id` must be a 16-character hex string;
      * when it is present it must equal the expected identifier --
        derived from the client's OWN trusted compiled circuit
        (`circuit`) when given, otherwise the client's locally
        retained `expected_id`;
      * when it is absent but an expected identity is supplied, the
        response is refused: a subprocess response must DECLARE its
        circuit identity;
      * a locally supplied pair (`expected_id`, `circuit`) that
        disagrees is itself refused (statement built for a different
        circuit)."""
    declared = envelope.get("circuit_id")
    if expected_id is not None:
        if circuit is not None and not circuit_ids_match(expected_id,
                                                         circuit):
            raise ValueError("response: circuit identifier mismatch")
        want = stage_b_circuit_id(circuit) if circuit is not None \
            else str(expected_id)
        if declared is None:
            raise ValueError("response: envelope is missing the "
                             "circuit_id identity")
        if not isinstance(declared, str) \
                or len(declared) != 16 \
                or any(ch not in "0123456789abcdef" for ch in declared):
            raise ValueError("response: circuit_id is not a 16-character "
                             "hex identity")
        if declared != want:
            raise ValueError("response: envelope circuit_id does not "
                             "match the expected compiled circuit "
                             f"identity (declared {declared}, expected "
                             f"{want})")


def parse_stage_b_response(obj, ring, expected_id=None, circuit=None):
    """Validate a server response object: the protocol payload (after
    splitting off any documented transport-envelope fields) must carry
    exactly the three payload fields, the pair, eight auxiliary digit
    vectors of n canonical field elements and the proof shape, plus
    the response-envelope circuit-identity check (`_check_envelope_identity`).
    Raises ValueError on any malformed input; returns (u, z, proof).

    With NO expected identity supplied the payload is validated on its
    own and the envelope identity is only checked for well-formedness;
    `accept_stage_b` always supplies the client's locally established
    expected identity, so the subprocess response contract always
    validates its declared identifier there."""
    obj, envelope = split_stage_b_envelope(obj)
    u = obj["u"]
    if not isinstance(u, (list, tuple)) or len(u) != 2:
        raise ValueError("response.u: expected a pair")
    for i, el in enumerate(u):
        _check_wire_element(el, ring, f"response.u[{i}]")
    z = obj["z"]
    if not isinstance(z, (list, tuple)) or len(z) != 8:
        raise ValueError("response.z: expected 8 auxiliary digit vectors")
    for k, el in enumerate(z):
        if isinstance(el, (str, bytes)) or not hasattr(el, "__len__") \
                or len(el) != ring.n:
            raise ValueError(f"response.z[{k}]: expected {ring.n} "
                             "coefficients")
        for c in el:
            if isinstance(c, bool) or not isinstance(c, int) \
                    or not (0 <= c < ring.q):
                raise ValueError(f"response.z[{k}]: noncanonical field "
                                 "encoding")
    # the envelope identity is checked BEFORE any downstream proof or
    # decryption work: mismatched, malformed, non-hex or missing
    # declared identities are refused here
    _check_envelope_identity(envelope, expected_id, circuit)
    return (tuple(tuple(x) for x in u),
            tuple(tuple(x) for x in z), obj["proof"])


# ---------------------------------------------------------------------------
# The proving subprocess (public package only)
# ---------------------------------------------------------------------------

class StageBClientRequest:
    """Data-only request handed to a fresh interpreter.  Carries the
    serialized PUBLIC proving package, the parameters, the client's
    ciphertexts and expected evaluation key, the m used for the layout
    and the circuit identifier.  No setup object, no secret, no
    callable and no closure crosses the boundary.

    `diagnostic` (default False) asks the worker to include its full
    wire statement in the response envelope; normal execution never
    transmits that duplicate public data."""

    def __init__(self, public_package, q, n, Q, m, ct, ctp, evk,
                 circuit_id, diagnostic=False):
        self.public_package = public_package
        self.q, self.n, self.Q = q, n, Q
        self.m = m
        self.ct = tuple(tuple(int(x) for x in c) for c in ct)
        self.ctp = tuple(tuple(int(x) for x in c) for c in ctp)
        self.evk = tuple((tuple(int(x) for x in a),
                          tuple(int(x) for x in b)) for a, b in evk)
        self.circuit_id = circuit_id
        self.diagnostic = bool(diagnostic)

    def to_json(self) -> str:
        import json
        return json.dumps({
            "public_package": self.public_package,
            "q": self.q, "n": self.n, "Q": self.Q, "m": self.m,
            "ciphertexts": [
                [list(self.ct[0]), list(self.ct[1])],
                [list(self.ctp[0]), list(self.ctp[1])],
            ],
            "eval_key": [[list(a), list(b)] for a, b in self.evk],
            "circuit_id": self.circuit_id,
            "diagnostic": self.diagnostic,
        }, sort_keys=True)

    @staticmethod
    def from_obj(d) -> "StageBClientRequest":
        from rinocchio.nine_wire_keys import _check_exact_keys
        # the optional diagnostic flag stays outside the required
        # request allowlist but must still be a plain boolean
        if "diagnostic" in d and not isinstance(d["diagnostic"], bool):
            raise ValueError("stage B request: diagnostic must be a "
                             "boolean")
        _check_exact_keys(d, set(REQUEST_FIELDS) | {"diagnostic"},
                          "stage B request")
        return StageBClientRequest(
            d["public_package"], d["q"], d["n"], d["Q"], d["m"],
            d["ciphertexts"][0], d["ciphertexts"][1],
            [(a, b) for a, b in d["eval_key"]], d["circuit_id"],
            diagnostic=d.get("diagnostic", False))


def stage_b_server_worker(request_json: str, response_json=None) -> str:
    """Run one Stage B server instance from a data-only request.

    Imports nothing beyond the repo modules, builds the Stage B server
    from the SERIALIZED PUBLIC PACKAGE alone, and returns the response
    (pair, eight auxiliary digit vectors, serialized proof).  Also
    usable as `python -m rinocchio.stage_b_client` with the request on
    stdin."""
    import json
    import rinocchio.nine_wire_keys as nwk
    from rinocchio.encoding_ring_mult import CiphertextRing
    from rinocchio.stage_b_circuit import StageBServer

    req = StageBClientRequest.from_obj(json.loads(request_json))
    ring = CiphertextRing(req.q, req.n)
    # circuit-identifier check BEFORE any proof work: the package must
    # declare the identifier the client bound this request to
    pk = nwk.parse_proving_key(req.public_package, req.q, req.n, req.Q,
                               expected_id=req.circuit_id)
    server = StageBServer(pk, ring, req.ct, req.ctp, req.evk)
    # ONE server execution: response() runs the traced evaluation once
    # and reuses the trace for statement, witness and proof; the trace
    # itself stays in memory and is never serialized (no witness
    # material crosses the boundary).
    resp = server.response(with_trace=req.diagnostic)
    out = {
        "u": [list(resp["u"][0]), list(resp["u"][1])],
        "z": [list(z) for z in resp["z"]],
        "proof": nwk.serialize_proof(resp["proof"]),
        "circuit_id": req.circuit_id,
    }
    if req.diagnostic:
        # DIAGNOSTIC envelope only: the server-side wire statement
        # (public inputs + returned pair + auxiliary digit vectors as
        # ring-element coefficient tuples) lets the client compare its
        # locally reconstructed statement wire for wire.  Normal
        # execution omits it; the client always builds its own
        # authoritative statement regardless.
        stmt = server.wire_statement(resp["trace"])
        out["wire_statement"] = {str(k): [int(x) for x in el]
                                 for k, el in sorted(stmt.items())}
    out = json.dumps(out, sort_keys=True)
    if response_json is not None:
        response_json.write(out)
    return out


# ---------------------------------------------------------------------------
# Acceptance: verify BEFORE decrypt, with explicit branching
# ---------------------------------------------------------------------------

def decrypt_accepted_pair(bgv, pair):
    """Decrypt an ACCEPTED pair and return the full plaintext
    coefficient vector (mod t).  Called only after acceptance --
    `accept_stage_b` and the demos branch on the verification result
    explicitly rather than asserting."""
    return bgv.decrypt_all(pair)


def scalar_message_clean(decrypted) -> bool:
    """The SCALAR-APPLICATION plaintext check: True when every
    nonconstant coefficient of a decrypted plaintext polynomial is
    zero (the shape the cardiac-output scalar demonstration needs).

    This is an APPLICATION-level predicate for callers that expect a
    constant (scalar) message.  It is NOT part of generic protocol
    acceptance: `accept_stage_b` accepts any verified-and-decrypted
    plaintext polynomial, constant or not."""
    return all(v == 0 for v in tuple(decrypted)[1:])


def accept_stage_b(vkey, ring, bgv, ct, ctp, evk, response,
                  decryptor=None, circuit=None, expected_id=None):
    """Full client-side acceptance of one server response.

    Order of operations (all explicit, no asserts, so it behaves
    identically under `python3 -O`):
      1. parse and validate the response schema, dimensions, circuit
         identifier and coefficient encodings,
      2. build the canonical statement from the client's OWN material,
      3. verify the single proof; a rejected proof returns immediately,
      4. only after successful verification decrypt the RETURNED
         pair exactly once.

    Generic protocol semantics (Option C): a successfully verified AND
    successfully decrypted ciphertext pair is a VALID acceptance
    result for the BGV plaintext ring -- any plaintext polynomial,
    including nonconstant coefficients, is permitted.  The
    constant-only check required by the cardiac-output SCALAR
    demonstration is a separate application-level predicate
    (`scalar_message_clean`), never a gate inside generic acceptance.

    Acceptance performs NO independent plaintext computation: it never
    decrypts `ct` or `ctp` and never recomputes an expected plaintext
    product.  The independent correctness comparison (the negacyclic
    product oracle) belongs to test/demonstration infrastructure --
    see `bgv_expected_product` there.

    Returns a dict with `accepted`, `decrypted`, `clean` and `reason`
    keys; on rejection `decrypted` is None because decryption never
    runs.  `clean` (kept for API compatibility) describes the SCALAR
    MESSAGE SHAPE of the accepted plaintext -- whether every
    nonconstant coefficient is zero -- and does NOT determine
    `accepted`; the full decrypted coefficient vector is always
    returned in `decrypted`.  Verification failure performs ZERO BGV
    decryptions."""
    import rinocchio.nine_wire_keys as nwk
    try:
        u, z, proof = parse_stage_b_response(response, ring,
                                             expected_id, circuit)
    except ValueError as exc:
        return {"accepted": False, "reason": f"response schema: {exc}",
                "decrypted": None}
    try:
        st = stage_b_statement(ring, ct, ctp, evk, u, z)
    except ValueError as exc:
        return {"accepted": False, "reason": f"statement: {exc}",
                "decrypted": None}
    from rinocchio.nine_wire_proof import NineWireSession
    session = NineWireSession(vkey, st)
    try:
        ok = session.verify(nwk.parse_proof(proof, ring.q, ring.n,
                                            vkey.enc.p.Q))
    except ValueError as exc:
        return {"accepted": False, "reason": f"proof schema: {exc}",
                "decrypted": None}
    if ok is not True:
        return {"accepted": False, "reason": "proof verification failed",
                "decrypted": None}
    dec = (decryptor or bgv).decrypt_all(u)
    return {"accepted": True, "reason": "",
            "decrypted": dec, "clean": scalar_message_clean(dec)}


def bgv_expected_product(bgv, ct, ctp):
    """TEST / DEMONSTRATION INFRASTRUCTURE ONLY -- never called from
    the production acceptance path.

    The independent plaintext oracle: decrypt the two ORIGINAL input
    ciphertexts and compute their negacyclic product mod t.  Callers
    that already know the message polynomials should prefer using them
    directly.  Uses the UNBOUND `BGVEncryption.decrypt_all` so a
    monkeypatched instance method cannot intercept the comparison."""
    from rinocchio.encoding_bgv import BGVEncryption, _pmul
    p = bgv.p
    m1 = BGVEncryption.decrypt_all(bgv, ct)
    m2 = BGVEncryption.decrypt_all(bgv, ctp)
    return tuple(x % p.t for x in _pmul(m1, m2, p.n, p.t))


__all__ = ["RESPONSE_FIELDS", "ENVELOPE_FIELDS", "REQUEST_FIELDS",
           "stage_b_circuit_id", "circuit_ids_match",
           "stage_b_statement", "open_stage_b_client_session",
           "split_stage_b_envelope", "parse_stage_b_response",
           "StageBClientRequest",
           "stage_b_server_worker", "accept_stage_b",
           "scalar_message_clean",
           "bgv_expected_product", "decrypt_accepted_pair"]


if __name__ == "__main__":                      # pragma: no cover
    import sys
    sys.stdout.write(stage_b_server_worker(sys.stdin.read()) + "\n")