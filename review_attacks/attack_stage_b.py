"""Forgery 2: Stage B (the relinearized-product path) at the Demo 3 /
test parameters.  A key-less server that holds only the public proving
package returns an ATTACKER-CHOSEN ciphertext instead of Enc(70*72);
the client's real acceptance path (accept_stage_b) verifies the proof
and decrypts the attacker's value."""
import random
import sys
import time

from rinocchio.encoding_bgv import BGVEncryption, BGVParams
from rinocchio.encoding_regev import RegevParams
from rinocchio.encoding_ring_mult import CiphertextRing
from rinocchio.nine_wire_keys import (parse_proving_key, serialize_proof,
                                      serialize_proving_key)
from rinocchio.nine_wire_proof import NineWireSetup
from rinocchio.stage_b_circuit import (StageBServer, W_U0, W_U1,
                                       stage_b_scalar_constraints,
                                       to_nine_wire_circuit,
                                       wire_index_lists)
import rinocchio.stage_b_client as sbc
from forge_lib import forge_proof

T3, Q3, N3, M3 = 1 << 16, 72057594037928897, 32, 57
ENCQ = (1 << 190) + 51
t0 = time.time()
ring = CiphertextRing(Q3, N3, rng=random.Random(7))
gates, _ = stage_b_scalar_constraints(ring, m=M3, q_host=Q3)
c9 = to_nine_wire_circuit(ring, gates)
setup = NineWireSetup(ring, c9, RegevParams(q=Q3, Q=ENCQ, n=N3, depth=3,
                                            sigma=1, lin_coeffs=Q3),
                      random.Random(8))
vk = setup.verification_key()
pk = parse_proving_key(serialize_proving_key(setup.public_key()),
                       Q3, N3, ENCQ)             # forger: public data only
print(f"setup done in {time.time() - t0:.0f}s")

client = BGVEncryption(BGVParams(t=T3, q=Q3, n=N3))
client.keygen()
evk = client.relin_key()
ct = client.encrypt(client.pk, 70)
ctp = client.encrypt(client.pk, 72)

# --- malicious server: honest trace for the witness, then lie ---------
server = StageBServer(pk, ring, ct, ctp, evk)
trace = server.traced_evaluation()
st = server.wire_statement(trace)
wit = server.witness(trace)
evil = client.encrypt(client.pk, 1234)   # anyone can encrypt under pk
st[W_U0], st[W_U1] = tuple(evil[0]), tuple(evil[1])
ix = wire_index_lists()
d0, d1 = ix["d0"], ix["d1"]
side_mid = {s: dict(wit) for s in ("L", "R", "O")}
# d0/d1 appear on the L side only in the two output equalities
#   u0 - d0 - sum pb = 0  and  u1 - d1 + sum pa = 0,
# so shifting their L-side copies absorbs the forged outputs.
side_mid["L"][d0] = ring.add(wit[d0], ring.sub(evil[0], trace["u"][0]))
side_mid["L"][d1] = ring.add(wit[d1], ring.sub(evil[1], trace["u"][1]))
proof = forge_proof(pk, st, side_mid)
response = {"u": [list(evil[0]), list(evil[1])],
            "z": [list(z) for z in trace["z"]],
            "proof": serialize_proof(proof)}

# --- honest client acceptance path ------------------------------------
out = sbc.accept_stage_b(vk, ring, client, ct, ctp, evk, response)
print("client accepted:", out["accepted"], out.get("reason"))
if out["accepted"]:
    print("client decrypted 'verified' product:", out["decrypted"][0],
          "(true product 70*72 = 5040)")
print(f"total {time.time() - t0:.0f}s")
sys.exit(0 if out["accepted"] and out["decrypted"][0] == 1234 else 1)
