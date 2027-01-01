"""nine_wire_stage_a.py -- the Stage-A ciphertext statement for the
nine-element proof (spec Sec. 6 "Verify").

The generic verifier in nine_wire_proof.py checks a proof against a
statement given as PUBLIC WIRE VALUES.  Stage A proves encrypted
multiplication over the ciphertext-component ring, so the statement has
to be derived from the actual ciphertexts:

    ct  = (c0,  c1)    the client's retained input ciphertexts
    ctp = (c0', c1')   the client's retained input ciphertexts
    out = (d0,  d1, d2) the EXACT returned triple the client decrypts

This module maps those seven ciphertexts onto the Stage-A circuit's
wires (0 one, 1..4 inputs, 5..7 outputs, 8 the intermediate w) and
hands the verifier a designated-verifier session.  The mapping is data
only: it never recomputes a ciphertext product, never reconstructs w
and never touches the gate equations -- the verifier reads the wire
values as its statement and checks the nine identities.
"""

from rinocchio.nine_wire_circuit import stage_a_circuit
from rinocchio.nine_wire_proof import NineWireProver, NineWireSetup

# Stage-A wire ids (see nine_wire_circuit.stage_a_circuit)
WIRE_ONE, WIRE_C0, WIRE_C1 = 0, 1, 2
WIRE_C0P, WIRE_C1P = 3, 4
WIRE_D0, WIRE_D1, WIRE_D2 = 5, 6, 7
WIRE_W = 8


def stage_a_wires(ring, ct, ctp, out):
    """The public wire statement for a Stage-A multiplication.

    `ct` and `ctp` are the two retained input ciphertext pairs, `out`
    the returned (d0, d1, d2).  The intermediate wire w is NOT part of
    the statement: only the prover supplies it as a witness.
    """
    c0, c1 = ct
    c0p, c1p = ctp
    d0, d1, d2 = out
    return {WIRE_ONE: tuple([1 % ring.q] + [0] * (ring.n - 1)),
            WIRE_C0: tuple(c0), WIRE_C1: tuple(c1),
            WIRE_C0P: tuple(c0p), WIRE_C1P: tuple(c1p),
            WIRE_D0: tuple(d0), WIRE_D1: tuple(d1), WIRE_D2: tuple(d2)}


def stage_a_setup(ring, enc_params, rng):
    """Build the Stage-A circuit on `ring` with freshly sampled gate
    points and run NineWireSetup.  Point selection is the shared
    ring-level sampler (pairwise unit differences per coordinate);
    NineWireSetup makes its own circuit snapshot, so no mutation of
    any template is involved.  Returns the setup object."""
    circuit = stage_a_circuit(ring, None)
    # let NineWireSetup sample the points itself: it snapshots them
    # into its own compiled circuit, which is the object any identity
    # check must be derived from
    return NineWireSetup(ring, circuit, enc_params, rng)


def stage_a_prover(pk):
    """The keyless Stage-A prover over a public proving package."""
    return NineWireProver(pk)


def stage_a_statement(ct, ctp, out, ring):
    """Convenience wrapper: the Stage-A wire statement."""
    return stage_a_wires(ring, ct, ctp, out)


def open_stage_a_session(vkey, ring, ct, ctp, out):
    """Open a designated-verifier session bound to the Stage-A statement
    built from the retained input ciphertexts and the returned output
    triple.  Returns a NineWireSession; call .verify(proof)."""
    return vkey.open(stage_a_wires(ring, ct, ctp, out))


__all__ = ["WIRE_ONE", "WIRE_C0", "WIRE_C1", "WIRE_C0P", "WIRE_C1P",
           "WIRE_D0", "WIRE_D1", "WIRE_D2", "WIRE_W", "stage_a_wires",
           "stage_a_statement", "stage_a_setup", "stage_a_prover",
           "open_stage_a_session"]