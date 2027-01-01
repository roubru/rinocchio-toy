"""Smoke test for the Session-4 nine-element Stage-A flow (not part of
the pytest suite; run manually).

Replaces smoke_ring_mult.py: it drives the designated verifier through
the statement (the retained input ciphertexts plus the exact returned
output triple) instead of the retired ten-element verifier, and reports
prover-side errors separately from verifier rejections.
"""
import random
import time

from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing
from rinocchio.nine_wire_proof import NineWireProver
from rinocchio.nine_wire_stage_a import (open_stage_a_session, stage_a_setup,
                               stage_a_wires)


def main():
    rng = random.Random(20261230)
    n = 32
    qb = 72057594037928897           # prime, 1 mod 64
    Q = (1 << 190) + 51              # covers alpha*K*q^2 combination noise
    t0 = time.time()
    ring = CiphertextRing(qb, n, rng=rng)
    params = RegevParams(q=qb, Q=Q, n=n, depth=3, sigma=1, lin_coeffs=qb)
    setup = stage_a_setup(ring, params, rng)
    print(f"setup: {time.time() - t0:.2f}s")
    pk, vk = setup.public_key(), setup.verification_key()
    prover = NineWireProver(pk)

    def elt(v):
        return tuple(v if i == 0 else 0 for i in range(n))

    ct = (elt(70), elt(3))
    ctp = (elt(72), elt(5))
    out = (ring.mul(ct[0], ctp[0]),
           ring.add(ring.mul(ct[0], ctp[1]), ring.mul(ct[1], ctp[0])),
           ring.mul(ct[1], ctp[1]))
    w = ring.mul(ct[0], ctp[1])
    wires = stage_a_wires(ring, ct, ctp, out)

    t0 = time.time()
    proof = prover.build_proof(wires, {8: w})
    print(f"prove: {time.time() - t0:.2f}s")
    session = open_stage_a_session(vk, ring, ct, ctp, out)
    t0 = time.time()
    ok = session.verify(proof)
    print(f"honest verify: {ok} ({time.time() - t0:.3f}s)")
    print(f"  counters: {session.calls}")

    # changed input ciphertext (a changed statement)
    bad_ct = (ring.add(ct[0], elt(1)), ct[1])
    print("changed input rejected:",
          not open_stage_a_session(vk, ring, bad_ct, ctp,
                                   out).verify(proof))

    # each changed output component
    for i in range(3):
        bad_out = list(out)
        bad_out[i] = ring.add(bad_out[i], elt(1))
        print(f"changed d{i} rejected:",
              not open_stage_a_session(vk, ring, ct, ctp,
                                       tuple(bad_out)).verify(proof))

    # changed proof element: still a valid encoding, so an identity
    # failure (False), not a validity abort
    for name in proof:
        bad = dict(proof)
        a0, c1 = bad[name][0]
        bad[name] = ((tuple((x + 1) % Q for x in a0), c1),) + bad[name][1:]
        try:
            res = open_stage_a_session(vk, ring, ct, ctp,
                                       out).verify(bad)
            print(f"tampered {name} rejected:", not res)
        except ValueError as e:
            print(f"tampered {name} rejected: True (malformed: {e})")

    # prover-side error vs verifier rejection: distinct outcomes
    try:
        prover.build_proof(wires, {8: ring.sample_unit()})
        print("bad witness: NOT caught (FAIL)")
    except ValueError as e:
        print(f"bad witness (prover-side error): caught -- {e}")
    bad_out = (ring.add(out[0], elt(1)), out[1], out[2])
    print("wrong statement (verifier rejection):",
          not open_stage_a_session(vk, ring, ct, ctp, bad_out
                                   ).verify(proof))

    # zero-knowledge mode (paper Sec. 5.1): the same statement and
    # witness, blinded per proof; the verifier is UNCHANGED
    t0 = time.time()
    zk_proof = prover.build_proof(wires, {8: w}, zero_knowledge=True)
    print(f"prove (zk): {time.time() - t0:.2f}s")
    print(f"honest verify (zk): "
          f"{open_stage_a_session(vk, ring, ct, ctp, out).verify(zk_proof)}")
    print("zk proof differs from plain:", zk_proof != proof)
    print("zk proof differs across draws:",
          zk_proof != prover.build_proof(wires, {8: w},
                                         zero_knowledge=True))
    print("zk proof, wrong statement rejected:",
          not open_stage_a_session(vk, ring, ct, ctp,
                                   (ring.add(out[0], elt(1)), out[1],
                                    out[2])).verify(zk_proof))

    # random plaintext pairs, with nonconstant coefficients in the
    # input ciphertexts
    fails = 0
    for _ in range(10):
        a, b = rng.randrange(1, qb), rng.randrange(1, qb)
        ct_r = (elt(a), elt(rng.randrange(qb)))
        ctp_r = (elt(b), elt(rng.randrange(qb)))
        o_r = (ring.mul(ct_r[0], ctp_r[0]),
               ring.add(ring.mul(ct_r[0], ctp_r[1]),
                        ring.mul(ct_r[1], ctp_r[0])),
               ring.mul(ct_r[1], ctp_r[1]))
        w_r = ring.mul(ct_r[0], ctp_r[1])
        wr = stage_a_wires(ring, ct_r, ctp_r, o_r)
        pr = prover.build_proof(wr, {8: w_r})
        if not open_stage_a_session(vk, ring, ct_r, ctp_r,
                                    o_r).verify(pr):
            fails += 1
    print(f"random pairs: {10 - fails}/10 verified")


if __name__ == "__main__":
    main()