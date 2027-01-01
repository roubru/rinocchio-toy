"""Check 4: the 'zero-knowledge' mode leaks the witness to ANY observer.

Proof slots are exact public linear combinations of CRS ciphertexts
(no re-randomization, no noise flooding), so the a-part of a proof slot
is sum_k coeff_k * a(column_k) mod Q.  With few columns this linear
system has a unique solution, and the prover's coefficients -- the
witness AND the blinding deltas -- fall out, using only pk and the proof.
"""
import random
import sys

from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing, find_qb
from rinocchio.nine_wire_circuit import three_side_circuit
from rinocchio.nine_wire_proof import NineWireProver, NineWireSetup

n = 8
q = find_qb(n=n, bits=20)
Q = (1 << 100) + 277
rng = random.Random(3)
ring = CiphertextRing(q=q, n=n, rng=rng)
gp = ring.sample_gate_points(2)
setup = NineWireSetup(ring, three_side_circuit(ring, gp),
                      RegevParams(q=q, Q=Q, n=n, depth=3, sigma=1,
                                  lin_coeffs=q), rng, gate_points=gp)
pk = setup.public_key()
secret_m = ring.sample_unit()                     # the private witness
u, v = ring.sample_unit(), ring.sample_unit()
m = ring.mul(u, v)
z = ring.mul(m, m)
st = {0: (1,) + (0,) * (n - 1), 1: u, 2: v, 3: z}
proof = NineWireProver(pk).build_proof(st, {4: m}, zero_knowledge=True)

# observer: solve a(A_c) = x * a(Lcol[4]_c) + y * a(Tblind[L]_c) mod Q
recovered = []
for c in range(n):
    a_pf = proof["A"][c][0]
    a1 = pk.cols["Lcol[4]"][0][c][0]
    a2 = pk.cols["Tblind[L]"][0][c][0]
    det = (a1[0] * a2[1] - a1[1] * a2[0]) % Q
    inv = pow(det, -1, Q)
    x = (a_pf[0] * a2[1] - a_pf[1] * a2[0]) * inv % Q
    y = (a1[0] * a_pf[1] - a1[1] * a_pf[0]) * inv % Q
    ok = all((x * p + y * r - s) % Q == 0 for p, r, s in zip(a1, a2, a_pf))
    recovered.append(x if ok else None)
truth = ring.crt_coords(m)
print("witness CRT coords recovered from a ZK proof + pk:",
      recovered == truth)
sys.exit(0 if recovered == truth else 1)
