### After a couple of hallucinations from local AI, I caved in and asked ChatGPT 5.6 and got this setup for GR(2^8,2)
from sage.all import *
# GR(2^8, 2)
R = Zmod(2**8)                    # Coefficient ring R = Z/256Z
S = PolynomialRing(R, 't')        # Polynomial ring S = (Z/256Z)[t]
S_t = S.gen()                     # Indeterminate t of polynomial ring S
f = S_t**2 + S_t + 1              # Defining polynomial (irreducible mod 2 over F_2)
Q = S.quotient(f, 't')            # Quotient ring Q = S/(f) = (Z/256Z)[t]/(t^2+t+1)
Q_t = Q.gen()                      # Image of S_t in Q; satisfies Q_t^2 + Q_t + 1 = 0
###
A = PolynomialRing(Q, 'X')
X = A.gen()

def interpolate_wires_for_selector(gate_pts, gate):
    num = prod(X - gate_pts[j] for j in range(len(gate_pts)) if j != gate)
    den = prod(gate_pts[gate] - gate_pts[j] for j in range(len(gate_pts)) if j != gate)
    return num / den


def construct_selectors(gate_pts, wire_tables):
    sigma = {g: interpolate_wires_for_selector(gate_pts, g) for g in range(len(gate_pts))}
    sel = {}
    for side, table in wire_tables.items():
        for k, coeffs in table.items():
            sel[(side, k)] = sum(c * sigma[g] for g, c in enumerate(coeffs))
    return sel


def combine_polynomials(sel, side, indices, values):
    return sum(values[k] * sel[(side, k)] for k in indices)


def setup_polynomials():
    I_io = {0, 1, 2, 6}
    I_mid = {3, 4, 5}
    L_in = {0:(0,0), 1:(0,1), 2:(1,0), 3:(0,0), 4:(0,0), 5:(0,1), 6:(0,0)}
    R_in = {0:(2,1), 1:(0,0), 2:(0,0), 3:(0,0), 4:(0,0), 5:(0,0), 6:(0,0)}
    O_out = {0:(0,0), 1:(0,0), 2:(0,0), 3:(0,0), 4:(0,0), 5:(1,0), 6:(0,1)}
    wire_tables = {"L": L_in, "R": R_in, "O": O_out}
    gate_pts = [Q(0), 1 + Q_t]
    Vpoly = X**2 - (1 + Q_t)*X
    sel = construct_selectors(gate_pts, wire_tables)
    return sel, I_io, I_mid, gate_pts, Vpoly


def rinocchio_setup():
    s = Q(0 + 1 * S_t)
    blind_l = Q(13)
    blind_r = Q(15)
    blind_o = blind_l * blind_r
    alpha = Q(21 + S_t)
    alpha_l = Q(23 + 2*S_t)
    alpha_r = Q(20 + 3*S_t)
    alpha_o = Q(5*S_t)
    beta = Q(128)
    sel, I_io, I_mid, gate_pts, Vpoly = setup_polynomials()
    bl = [blind_l * sel[("L", k)](s) for k in sorted(I_mid)]
    br = [blind_r * sel[("R", k)](s) for k in sorted(I_mid)]
    bo = [blind_o * sel[("O", k)](s) for k in sorted(I_mid)]
    sp = [s**i for i in range(3)]
    crs = {
        "s_powers":          sp,
        "alpha_s_powers":    [alpha * v for v in sp],
        "blinded_l_mid":     bl,
        "blinded_r_mid":     br,
        "blinded_o_mid":     bo,
        "alpha_blinded_l_mid": [alpha_l * v for v in bl],
        "alpha_blinded_r_mid": [alpha_r * v for v in br],
        "alpha_blinded_o_mid": [alpha_o * v for v in bo],
        "beta_sum":          [beta * (l + r + o) for l, r, o in zip(bl, br, bo)],
    }
    vk = (s, alpha, alpha_l, alpha_r, alpha_o, beta,
          blind_l, blind_r, blind_o, crs)
    return vk, (sel, I_io, I_mid, gate_pts, Vpoly)   # bundle the circuit


def construct_proof(crs, circuit, u, w, p):
    """Build the proof. p = L*R - O is computed by the caller, so it is
    evaluated exactly once."""
    sel, I_io, I_mid, gate_pts, Vpoly = circuit
    idx = {k: i for i, k in enumerate(sorted(w))}

    h, r = divmod(p, Vpoly)
    if r != 0:
        raise ValueError("witness does not satisfy the circuit")
    h_coeffs = list(h)  # low to high, incl. zeros; zero polynomial -> [0]
    if len(h_coeffs) > len(crs["s_powers"]):
        raise ValueError("quotient h has degree beyond the CRS s_powers")

    A     = sum(w[k] * crs["blinded_l_mid"][idx[k]]       for k in w)
    A_hat = sum(w[k] * crs["alpha_blinded_l_mid"][idx[k]] for k in w)
    B     = sum(w[k] * crs["blinded_r_mid"][idx[k]]       for k in w)
    B_hat = sum(w[k] * crs["alpha_blinded_r_mid"][idx[k]] for k in w)
    C     = sum(w[k] * crs["blinded_o_mid"][idx[k]]       for k in w)
    C_hat = sum(w[k] * crs["alpha_blinded_o_mid"][idx[k]] for k in w)
    D     = sum(c * v for c, v in zip(h_coeffs, crs["s_powers"]))
    D_hat = sum(c * v for c, v in zip(h_coeffs, crs["alpha_s_powers"]))
    # F = beta * L_span(s), L_span = r_v V_mid + r_w W_mid + r_y Y_mid
    F     = sum(w[k] * crs["beta_sum"][idx[k]] for k in w)

    return (A, A_hat, B, B_hat, C, C_hat, D, D_hat, F)

def enc_in_image(x):
    """Placeholder: identity encoding -> every element of Q is a valid encoding."""
    return True


def verify(vk, circuit, u, pi):
    """Verify a Rinocchio proof. Only vk, the circuit, the public input u and
    the proof pi are trusted; the mid values w and p are NOT passed in.
    The public part of p(s) is recomputed here from CRS + u."""
    s, alpha, alpha_l, alpha_r, alpha_o, beta = vk[:6]
    r_v, r_w, r_y = vk[6], vk[7], vk[8]        # blind_l, blind_r, blind_o
    crs = vk[9]

    sel, I_io, I_mid, gate_pts, Vpoly = circuit
    A, A_hat, B, B_hat, C, C_hat, D, D_hat, F = pi

    # 0. every proof element must be a valid encoding
    if not all(enc_in_image(e) for e in pi):
        return False

    # 1. public wire evaluations at s (from u + selectors, no mid values)
    def wire_val(side, values, indices):
        return sum(values[k] * sel[(side, k)](s) for k in indices)
    L_io_s = wire_val("L", u, I_io)
    R_io_s = wire_val("R", u, I_io)
    O_io_s = wire_val("O", u, I_io)
    P = L_io_s * R_io_s - O_io_s               # public part of p(s) = (L*R - O)(s)

    # 2. core QRP check (ring ops only, no division):
    #    r_v r_w p(s) = r_v r_w P + r_v L_io(s) B + r_w A R_io(s) + (A B - C)
    #    with p(s) = V(s) h(s) = V(s) D
    lhs = A*B - C + r_v*r_w*P + r_v*L_io_s*B + r_w*A*R_io_s
    rhs = r_v*r_w*Vpoly(s)*D
    if lhs != rhs:
        return False

    # 3. span consistency: F = beta*(r_v L_mid + r_w R_mid + r_y O_mid)(s)
    #                          = beta*(A + B + C)
    if F != beta*(A + B + C):
        return False

    # 4. alpha-consistency (no-op under identity encoding;
    #    meaningful once the encoding is non-trivial)
    if A_hat != alpha_l*A: return False
    if B_hat != alpha_r*B: return False
    if C_hat != alpha_o*C: return False
    if D_hat != alpha*D:   return False

    return True


def rinocchio():
    vk, circuit = rinocchio_setup()
    sel, I_io, I_mid, gate_pts, Vpoly = circuit
    crs = vk[-1]

    u = {0: Q(1), 1: Q(90), 2: Q(60), 6: Q(210)}
    w = {3: Q(0), 4: Q(0), 5: Q(120)}

    # p(X) = L(X)R(X) - O(X), computed exactly once
    Lp = combine_polynomials(sel, "L", I_io, u) + combine_polynomials(sel, "L", I_mid, w)
    Rp = combine_polynomials(sel, "R", I_io, u) + combine_polynomials(sel, "R", I_mid, w)
    Op = combine_polynomials(sel, "O", I_io, u) + combine_polynomials(sel, "O", I_mid, w)
    p  = Lp * Rp - Op
    print("witness satisfies the circuit:", p % Vpoly == 0)

    pi = construct_proof(crs, circuit, u, w, p)
    print("proof:", pi)
    print("valid proof accepted:", verify(vk, circuit, u, pi))

    # negative test: corrupt the proof, verifier must reject
    bad_pi = pi[:4] + (Q(128),) + pi[5:]
    print("tampered proof rejected:", not verify(vk, circuit, u, bad_pi))


if __name__ == "__main__":
    rinocchio()