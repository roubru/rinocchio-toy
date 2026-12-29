"""Smoke test for the Stage-A ring-multiplication SNARK (not part of the
pytest suite; run manually)."""
import random
import time

from encoding_regev import RegevParams
from encoding_ring_mult import (CiphertextRing, RingMultSetup,
                                RingMultProver, RingMultVerifier)


def main():
    rng = random.Random(20261228)
    n = 32
    qb = 72057594037928897           # prime, 1 mod 64; 56-bit for the
                                     # raw-tensor decryption window
    Q = (1 << 190) + 51              # covers alpha*K*q^2 combination noise
    t0 = time.time()
    ring = CiphertextRing(qb, n, rng=rng)
    params = RegevParams(q=qb, Q=Q, n=n, depth=2, sigma=1, lin_coeffs=qb)
    setup = RingMultSetup(ring, params, rng)
    print(f"setup: {time.time() - t0:.2f}s")
    prover = RingMultProver(setup)
    verifier = RingMultVerifier(setup)

    def elt(v):
        return tuple(v if i == 0 else 0 for i in range(n))

    # honest: 70 * 72
    ct = (elt(70), elt(3))
    ctp = (elt(72), elt(5))
    t0 = time.time()
    proof, d0, d1, d2 = prover.build_proof(ct, ctp)
    print(f"prove: {time.time() - t0:.2f}s")
    ok = verifier.verify(ct, ctp, d0, d1, d2, proof)
    print("honest verify:", ok)

    # tamper: input ciphertext
    bad_ct = (ring.add(ct[0], elt(1)), ct[1])
    print("tampered input rejected:",
          not verifier.verify(bad_ct, ctp, d0, d1, d2, proof))

    # tamper: each output component
    for i, (a, b, c) in enumerate(
            ((ring.add(d0, elt(1)), d1, d2),
             (d0, ring.add(d1, elt(1)), d2),
             (d0, d1, ring.add(d2, elt(1))))):
        print(f"tampered d{i} rejected:",
              not verifier.verify(ct, ctp, a, b, c, proof))

    # tamper: proof element
    for name in proof:
        bad = dict(proof)
        a0, c1 = bad[name][0]
        bad[name] = ((tuple((x + 1) % Q for x in a0), c1),) + bad[name][1:]
        print(f"tampered {name} rejected:",
              not verifier.verify(ct, ctp, d0, d1, d2, bad))

    # inconsistent witness: random w
    bad_w = ring.sample_unit()
    try:
        prover.build_proof(ct, ctp, witness_w=bad_w)
        print("bad witness: NOT caught (FAIL)")
    except ValueError:
        print("bad witness rejected: True")

    # random plaintext pairs
    fails = 0
    for trial in range(10):
        a, b = rng.randrange(1, qb), rng.randrange(1, qb)
        ct_r = (elt(a), elt(rng.randrange(qb)))
        ctp_r = (elt(b), elt(rng.randrange(qb)))
        pr, x0, x1, x2 = prover.build_proof(ct_r, ctp_r)
        if not verifier.verify(ct_r, ctp_r, x0, x1, x2, pr):
            fails += 1
    print(f"random pairs: {10 - fails}/10 verified")


if __name__ == "__main__":
    main()