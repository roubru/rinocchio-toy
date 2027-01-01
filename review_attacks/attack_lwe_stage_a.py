"""Forgery 3: Demo 3 (Stage A) at the SHIPPED parameters.

The Regev encoding uses LWE dimension n = 32 with noise q*e + m of
about 2^61 inside Q ~ 2^190.  That is far outside any hard LWE regime:
LLL on ~64 public CRS slots recovers the encoding secret in seconds.
With it the attacker decodes tau, r_v, r_w, alpha_*, and forges a proof
that the client's verify-before-decrypt path accepts for a WRONG triple.
"""
import random
import sys
import time

from fpylll import IntegerMatrix, LLL

from rinocchio.encoding_bgv import BGVEncryption, BGVParams, _center
from rinocchio.encoding_regev import RegevParams, RegevEncoding
from rinocchio.encoding_ring_mult import CiphertextRing
from rinocchio.nine_wire_keys import parse_proving_key, serialize_proving_key
from rinocchio.nine_wire_stage_a import (open_stage_a_session, stage_a_setup,
                                         stage_a_wires)

t_, qb, Q, n = 1 << 16, 72057594037928897, (1 << 190) + 51, 32
rng = random.Random(2027)
ring = CiphertextRing(qb, n, rng=rng)
params = RegevParams(q=qb, Q=Q, n=n, depth=3, sigma=1, lin_coeffs=qb)
setup = stage_a_setup(ring, params, rng)
vkey = setup.verification_key()
pub = parse_proving_key(serialize_proving_key(setup.public_key()), qb, n, Q)

# ---- 1. LWE key recovery from public CRS slots -----------------------
t0 = time.time()
samples = []
for name in ("Power[0]", "Power[1]", "Power[2]"):
    samples += list(pub.cols[name][0])      # 32 slots each
samples = samples[:72]
m = len(samples)
K = 1 << 62                                 # embedding constant ~ |err|
rows = []
for i in range(m):                          # Q * e_i
    rows.append([Q if j == i else 0 for j in range(m)] + [0])
for j in range(n):                          # columns of A
    rows.append([samples[i][0][j] for i in range(m)] + [0])
rows.append([samples[i][1] for i in range(m)] + [K])   # target b
B = IntegerMatrix.from_matrix(rows)
LLL.reduction(B)
err = None
for r in range(B.nrows):
    row = [B[r, c] for c in range(m + 1)]
    if abs(row[-1]) == K:
        err = [(-x if row[-1] < 0 else x) for x in row[:m]]
        # b - err = A s  => err = b - A s, sign as embedded
        break
assert err is not None, "no embedding vector found"
# solve A s = b - err (mod Q) by Gaussian elimination on 32 samples
M = [[samples[i][0][j] % Q for j in range(n)] + [(samples[i][1] - err[i]) % Q]
     for i in range(m)]
s = [0] * n
piv_rows = []
row = 0
for col in range(n):
    import math
    p = next(r for r in range(row, m) if math.gcd(M[r][col], Q) == 1)
    M[row], M[p] = M[p], M[row]
    inv = pow(M[row][col], -1, Q)
    M[row] = [x * inv % Q for x in M[row]]
    for r in range(m):
        if r != row and M[r][col]:
            f = M[r][col]
            M[r] = [(x - f * y) % Q for x, y in zip(M[r], M[row])]
    row += 1
s = [M[i][n] for i in range(n)]
print(f"LWE secret recovered in {time.time() - t0:.1f}s; "
      f"matches verifier key: {s == list(vkey.enc.sk)}")

# ---- 2. decode the trapdoor with the stolen key -----------------------
enc = RegevEncoding(params, rng=random.Random(5))
enc.sk = s
dec = lambda col: [enc.decode(sl) for sl in pub.cols[col][0]]
tau = dec("Power[1]")
T_tau = [pub.interp.target_at(c, tau[c]) for c in range(n)]
r_v = [x * pow(T, -1, qb) % qb for x, T in zip(dec("Tblind[L]"), T_tau)]
r_w = [x * pow(T, -1, qb) % qb for x, T in zip(dec("Tblind[R]"), T_tau)]
r_y = [a * b % qb for a, b in zip(r_v, r_w)]
alpha_y = dec("TblindHat[O]")[0] * pow(dec("Tblind[O]")[0], -1, qb) % qb
beta = pub.beta
print("decoded tau/r_v/r_w correct:",
      tau == vkey.tau_coords and r_v == vkey.r_v_coords
      and r_w == vkey.r_w_coords, "; alpha_y correct:", alpha_y == vkey.alpha_y)

# ---- 3. honest client, malicious server ------------------------------
bgv = BGVEncryption(BGVParams(t=t_, q=qb, n=n))
bgv.keygen()
c_sv, c_hr = bgv.encrypt(bgv.pk, 70), bgv.encrypt(bgv.pk, 72)
d0 = ring.mul(c_sv[0], c_hr[0])
d1 = ring.add(ring.mul(c_sv[0], c_hr[1]), ring.mul(c_sv[1], c_hr[0]))
d2 = ring.mul(c_sv[1], c_hr[1])
d0_evil = ring.add(d0, (1000,) + (0,) * (n - 1))   # decrypts to 5040+1000
st = stage_a_wires(ring, c_sv, c_hr, (d0_evil, d1, d2))
# V_io, W_io, Y_io at the stolen tau
coords = {k: ring.crt_coords(v) for k, v in st.items()}
def io(side, c):
    return sum(coords[k][c] * pub.interp.selector_eval(side, k, c, tau[c])
               for k in pub.circuit.public_wires) % qb
cvals = [(r_v[c] * io("L", c) * r_w[c] * io("R", c)
          - r_y[c] * io("O", c)) % qb for c in range(n)]
E = lambda vals: tuple(enc.encode(v) for v in vals)
zero = [0] * n
proof = {"A": E(zero), "A_hat": E(zero), "B": E(zero), "B_hat": E(zero),
         "C": E(cvals), "C_hat": E([alpha_y * v % qb for v in cvals]),
         "D": E(zero), "D_hat": E(zero),
         "F": E([beta * v % qb for v in cvals])}
ok = open_stage_a_session(vkey, ring, c_sv, c_hr, (d0_evil, d1, d2)).verify(proof)
print("client verify of forged triple:", ok)
sk = bgv.sk
s2 = bgv._pmul(sk, sk)
acc = [(x + y + z) % qb for x, y, z in
       zip(d0_evil, bgv._pmul(d1, sk), bgv._pmul(d2, s2))]
print("client decrypts 'verified' product:", _center(acc[0], qb) % t_,
      "(true 5040)")
sys.exit(0 if ok else 1)
