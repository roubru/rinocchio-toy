"""Forgery 1: the repo's own three-side test circuit (u*v = m, m*m = z)
accepts ANY public output z, using only the public proving key.
Also checks that every alpha factor is recoverable from the public key."""
import random
import sys

from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing, find_qb
from rinocchio.nine_wire_circuit import three_side_circuit
from rinocchio.nine_wire_proof import NineWireSetup, NineWireSession
from rinocchio import nine_wire_keys as nwk
from forge_lib import forge_proof, recover_alphas

Q4 = find_qb(n=4, bits=20)
rng = random.Random(1)
ring = CiphertextRing(q=Q4, n=4, rng=rng)
gp = ring.sample_gate_points(2)
setup = NineWireSetup(ring, three_side_circuit(ring, gp),
                      RegevParams(q=Q4, Q=(1 << 80) + 27, n=4, depth=3,
                                  sigma=1, lin_coeffs=Q4), rng,
                      gate_points=gp)
vk = setup.verification_key()
# the forger gets the SERIALIZED public package only
pk = nwk.parse_proving_key(nwk.serialize_proving_key(setup.public_key()), Q4, 4, (1 << 80) + 27)

one = (1, 0, 0, 0)
def const(x): return (x % Q4, 0, 0, 0)
u, v = 3, 5
ok_all = True
for z_false in (999, 0, 123456):
    st = {0: one, 1: const(u), 2: const(v), 3: const(z_false)}
    side_mid = {"L": {4: const(1)},          # m as left factor of gate 1
                "R": {4: const(z_false)},    # m as right factor of gate 1
                "O": {4: const(u * v)}}      # m as output of gate 0
    proof = forge_proof(pk, st, side_mid)
    ok = NineWireSession(vk, st).verify(proof)
    print(f"false statement u*v=m, m*m=z with u=3,v=5,z={z_false}: "
          f"verifier accepts = {ok}")
    ok_all &= ok

rec = recover_alphas(pk)
print("alphas recovered from the public key:", rec)
print("true alphas:", {"alpha_v": vk.alpha_v, "alpha_w": vk.alpha_w,
                       "alpha_y": vk.alpha_y, "alpha_h": vk.alpha_h})
print("beta in public key:", pk.beta, " verifier beta:", vk.beta)
sys.exit(0 if ok_all else 1)
