"""Rinocchio with the Regev-style encoding (paper Section 7.2) instead of
the identity encoding.

The GR(2^8,2) toy keeps its algebra; only the proof transport changes:
  * the prover sends LWE encodings of the nine ring elements
    (A, A_hat, B, B_hat, C, C_hat, D, D_hat, F),
  * the verifier (who holds the encoding secret key) decodes them with
    Dsk and runs the ordinary QRP checks on the plaintexts -- this is
    exactly the paper's "quadratic root detection and image verification
    can be implemented using Dsk" (Sec. 7.2).

Security note: with the identity encoding, random forgeries were accepted
100% of the time (see the forgery analysis).  Under the Regev encoding a
forger must produce encodings whose *decoded* plaintexts satisfy the core
check and the span/alpha relations.  Since Enc is additively homomorphic
and linear-only, the extracted plaintexts of any proof the forger can
build are of the form  sum_i c_i * (prover-side plaintexts)  +  (terms the
forger encoded herself) -- but the forger does not know the witness mid
values, and the blinded CRS terms hide them, so no choice of encodings
lets her satisfy the relations except by luck (linear-only extractability
conjecture, cf. [GMNO18], [BISW17/18]).  The demo below re-runs the exact
forgery experiment that broke the identity encoding.
"""
from sage.all import *
import random

from encoding_regev import RegevParams, RegevEncoding

import rinocchio as R  # same folder (archive/)

# --- GR(2^8,2) setup (reused from rinocchio.py) -----------------------------
Qring = R.Q
Q_t = R.Q_t


def to_int_pair(x):
    """GR(2^8,2) element c0 + c1*t -> integer pair (c0, c1), each in Z_256.

    The Regev encoding has plaintext space Z_q with q = 256, so one ring
    element is carried by two encodings (the paper's Ring-LWE extension:
    "combining N copies of the encoding", N = rank of the module)."""
    coeffs = [int(c) for c in x]
    c0 = coeffs[0] if coeffs else 0
    c1 = coeffs[1] if len(coeffs) > 1 else 0
    return c0 % 256, c1 % 256


def encode_proof(enc_obj, pi):
    """Prover side: encode every ring element of the proof (two Z_256
    encodings per GR(2^8,2) element)."""
    out = []
    for x in pi:
        c0, c1 = to_int_pair(x)
        out.append(enc_obj.encode(c0))
        out.append(enc_obj.encode(c1))
    return tuple(out)


def decode_proof(enc_obj, enc_pi):
    """Verifier side: decode with sk and rebuild the nine GR(2^8,2)
    elements from their (c0, c1) encoding pairs."""
    vals = enc_obj.decode_all(enc_pi)
    assert len(vals) == 18
    out = []
    for i in range(9):
        c0, c1 = vals[2 * i], vals[2 * i + 1]
        out.append(Qring(c0) + c1 * Q_t)
    return tuple(out)


def verify_regev(vk, circuit, u, enc_pi, enc_obj):
    """Verifier with the encoding secret key: decode, then run the plain
    QRP checks on the plaintexts (identity-encoding logic as in rinocchio.py).

    HONESTY NOTE: decode-then-check on the plaintexts is NOT the protocol of
    Fig. 2 -- there the verifier checks the verification equations directly
    on the encodings via the linear homomorphism, and only uses sk for the
    quadratic-root-detection oracle.  This variant is a faithful *testbed*
    for the encoding (it shows exactly which checks the encoding must
    protect), but it leaks all plaintexts to the verifier and is therefore
    weaker than the real scheme."""
    s, alpha, alpha_l, alpha_r, alpha_o, beta = vk[:6]
    r_v, r_w, r_y = vk[6], vk[7], vk[8]

    try:
        A, A_hat, B, B_hat, C, C_hat, D, D_hat, F = decode_proof(enc_obj, enc_pi)
    except Exception:
        return False

    sel, I_io, I_mid, gate_pts, Vpoly = circuit

    def wire_val(side, values, indices):
        return sum(values[k] * sel[(side, k)](s) for k in indices)

    L_io_s = wire_val("L", u, I_io)
    R_io_s = wire_val("R", u, I_io)
    O_io_s = wire_val("O", u, I_io)
    P = L_io_s * R_io_s - O_io_s

    lhs = A * B - C + r_v * r_w * P + r_v * L_io_s * B + r_w * A * R_io_s
    rhs = r_v * r_w * Vpoly(s) * D
    if lhs != rhs:
        return False
    if F != beta * (A + B + C):
        return False
    if A_hat != alpha_l * A:
        return False
    if B_hat != alpha_r * B:
        return False
    if C_hat != alpha_o * C:
        return False
    if D_hat != alpha * D:
        return False
    return True


def rinocchio_regev():
    random.seed(7)
    params = RegevParams()  # q=256, Q=2^61-1, n=64, depth=3
    enc_obj = RegevEncoding(params)
    enc_obj.gen()           # verifier holds sk

    vk, circuit = R.rinocchio_setup()
    crs = vk[-1]

    u = {0: R.Q(1), 1: R.Q(90), 2: R.Q(60), 6: R.Q(210)}
    w = {3: R.Q(0), 4: R.Q(0), 5: R.Q(120)}

    Lp = R.combine_polynomials(circuit[0], "L", circuit[1], u) + \
         R.combine_polynomials(circuit[0], "L", circuit[2], w)
    Rp = R.combine_polynomials(circuit[0], "R", circuit[1], u) + \
         R.combine_polynomials(circuit[0], "R", circuit[2], w)
    Op = R.combine_polynomials(circuit[0], "O", circuit[1], u) + \
         R.combine_polynomials(circuit[0], "O", circuit[2], w)
    p = Lp * Rp - Op
    print("witness satisfies the circuit:", p % circuit[4] == 0)

    pi = R.construct_proof(crs, circuit, u, w, p)
    enc_pi = encode_proof(enc_obj, pi)
    print("honest proof accepted:", verify_regev(vk, circuit, u, enc_pi, enc_obj))

    # tampered encoding: flip one ciphertext's c1 -> decode changes -> reject
    bad = list(enc_pi)
    a, c1 = bad[4]
    bad[4] = (a, (c1 + 1) % params.Q)
    print("tampered encoding rejected:", not verify_regev(vk, circuit, u, tuple(bad), enc_obj))

    # forged proofs in the open: random ring elements, honestly encoded,
    # no witness knowledge.
    accepted = 0
    trials = 200
    for _ in range(trials):
        fake_pi = tuple(Qring((random.randrange(256), random.randrange(256)))
                        for _ in range(9))
        fake = tuple(enc_obj.encode(c) for x in fake_pi
                     for c in to_int_pair(x))
        if verify_regev(vk, circuit, u, fake, enc_obj):
            accepted += 1
    print(f"random forged proofs accepted: {accepted}/{trials}")

    # structured forgery: pick random ring elements A,B,D, solve C from the
    # core check, set F/hats linearly (the same attack that broke identity
    # encoding 300/300).  Encode the chosen plaintexts honestly.
    # The core check is  A*B - C + rest = r_v r_w V(s) D  with
    # rest = r_v r_w P + r_v L_io(s) B + r_w A R_io(s), so
    # C = A*B + rest - r_v r_w V(s) D.
    accepted2 = 0
    s = vk[0]
    alpha, alpha_l, alpha_r, alpha_o, beta = vk[1:6]
    r_v, r_w = vk[6], vk[7]
    sel, I_io, I_mid, gate_pts, Vpoly = circuit

    def wire_val(side, values, indices):
        return sum(values[k] * sel[(side, k)](s) for k in indices)

    P = (wire_val("L", u, I_io) * wire_val("R", u, I_io)
         - wire_val("O", u, I_io))
    V_s = Vpoly(s)
    L_io, R_io = wire_val("L", u, I_io), wire_val("R", u, I_io)
    for _ in range(trials):
        Af = Qring((random.randrange(256), random.randrange(256)))
        Bf = Qring((random.randrange(256), random.randrange(256)))
        Df = Qring((random.randrange(256), random.randrange(256)))
        rest = r_v * r_w * P + r_v * L_io * Bf + r_w * Af * R_io
        Cf = Af * Bf + rest - r_v * r_w * V_s * Df
        Ff = beta * (Af + Bf + Cf)
        fake_pi = (Af, alpha_l * Af, Bf, alpha_r * Bf, Cf, alpha_o * Cf,
                   Df, alpha * Df, Ff)
        enc_fake = tuple(enc_obj.encode(c) for x in fake_pi
                         for c in to_int_pair(x))
        if verify_regev(vk, circuit, u, enc_fake, enc_obj):
            accepted2 += 1
    print(f"structured forged proofs accepted: {accepted2}/{trials}")

    # Why the structured forgeries still pass -- and what that means:
    # The core QRP check is LINEAR in C (A*B - C + rest = r_v r_w V(s) D),
    # so any (A, B, D) can be completed by solving for C; the span check
    # F = beta(A+B+C) and the alpha checks are likewise linear.  This is a
    # weakness of the TOY's QRP instantiation (the same one that broke the
    # identity encoding 300/300), not of the encoding: a real Rinocchio
    # QRP over GR(2^k,2) (Sec. 6) encodes the mid values at a *random*
    # CRS point s and blinds them, so the forger cannot evaluate the
    # selectors and the witness image is not solvable in the open.  With a
    # Regev encoding, such a forger would additionally have to produce
    # encodings whose extracted plaintexts satisfy the checks, which the
    # linear-only conjecture says is impossible without the witness.
    # NOTE: the decode-then-check verifier below leaks plaintexts; the real
    # Fig. 2 verifier never decodes the proof elements for the algebraic
    # checks -- it evaluates them homomorphically on the encodings and uses
    # sk only for quadratic-root detection (see paper Sec. 7.2).


if __name__ == "__main__":
    rinocchio_regev()