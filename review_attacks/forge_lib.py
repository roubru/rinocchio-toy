"""Forgery helpers that use ONLY the public proving package (pk).

Attack idea (Pinocchio/Rinocchio 101): the beta "span" element F is the
only thing that forces the prover to use the SAME wire assignment on the
L, R and O sides.  The repo publishes beta in the proving key, so F can
be computed as beta*(A+B+C) from ANY A, B, C.  A forger therefore picks
independent per-side values for every intermediate wire.
"""
from rinocchio.encoding_ring_mult import poly_mul

SIDES = ("L", "R", "O")


def forged_quotient(pk, side_coords):
    """side_coords[side][wire] -> list of CRT coordinates (all wires,
    public wires identical on every side).  Returns per-coordinate H."""
    circuit, interp, q = pk.circuit, pk.interp, pk.ring_q
    g = circuit.n_gates
    out = []
    for c in range(pk.ring_n):
        vals = {}
        for side in SIDES:
            gv = [0] * g
            for gi in range(g):
                acc = 0
                for k in range(circuit.n_wires):
                    s = circuit.sel_value(side, k, gi)
                    if s:
                        acc += s * side_coords[side][k][c]
                gv[gi] = acc % q
            poly = [0] * g
            for gi in range(g):
                for i, b in enumerate(interp.basis[c][gi]):
                    poly[i] = (poly[i] + gv[gi] * b) % q
            vals[side] = poly
        VW = poly_mul(vals["L"], vals["R"], q)
        P = [((VW[i] if i < len(VW) else 0)
              - (vals["O"][i] if i < len(vals["O"]) else 0)) % q
             for i in range(max(len(VW), len(vals["O"])))]
        while len(P) > 1 and P[-1] == 0:
            P.pop()
        t = interp.target[c]
        dh = max(len(P) - len(t), 0)
        h = [0] * (dh + 1)
        rem = list(P)
        for i in range(len(P) - len(t), -1, -1):
            lead = rem[i + len(t) - 1]
            h[i] = lead
            for j, tj in enumerate(t):
                rem[i + j] = (rem[i + j] - lead * tj) % q
        if any(rem):
            raise ValueError("per-side assignment does not satisfy gates")
        out.append(h)
    return out


def forge_proof(pk, statement, side_mid):
    """statement: public wire -> ring element (the FALSE statement).
    side_mid[side][wire] -> ring element for every intermediate wire."""
    q, n = pk.ring_q, pk.ring_n
    circuit = pk.circuit
    side_coords = {}
    for side in SIDES:
        d = {w: pk.crt_coords(el) for w, el in statement.items()}
        for w in circuit.mid_wires:
            d[w] = pk.crt_coords(side_mid[side][w])
        side_coords[side] = d
    H = forged_quotient(pk, side_coords)
    proof = {}
    for name, side in (("A", "L"), ("B", "R"), ("C", "O")):
        rows = [[side_coords[side][k][c] for c in range(n)]
                for k in circuit.mid_wires]
        proof[name] = pk.eval_combo(
            [pk.cols[f"{side}col[{k}]"][0] for k in circuit.mid_wires], rows)
        proof[name + "_hat"] = pk.eval_combo(
            [pk.cols[f"{side}hat[{k}]"][0] for k in circuit.mid_wires], rows)
    # F = beta * (A + B + C): beta is PUBLIC in the proving key
    proof["F"] = pk.evaluator.eval_slotwise(
        [proof["A"], proof["B"], proof["C"]], [[pk.beta] * n] * 3)
    deg = circuit.power_degree() + 1
    for name, col in (("D", "Power"), ("D_hat", "PowerHat")):
        proof[name] = tuple(
            pk.evaluator.eval_linear(
                [pk.cols[f"{col}[{i}]"][0][c] for i in range(deg)],
                [H[c][i] if i < len(H[c]) else 0 for i in range(deg)])
            for c in range(n))
    return {k: proof[k] for k in ("A", "A_hat", "B", "B_hat", "C", "C_hat",
                                  "D", "D_hat", "F")}


def recover_alphas(pk):
    """alpha_v, alpha_w, alpha_y, alpha_h from the public columns: every
    hat column is the base ciphertext times an integer, so dividing one
    ciphertext coordinate by the other reveals the factor."""
    Q = pk.Q
    out = {}
    k = pk.circuit.mid_wires[0]
    for side, name in (("L", "alpha_v"), ("R", "alpha_w"), ("O", "alpha_y")):
        base = pk.cols[f"{side}col[{k}]"][0][0]
        hat = pk.cols[f"{side}hat[{k}]"][0][0]
        out[name] = hat[0][0] * pow(base[0][0], -1, Q) % Q
    base = pk.cols["Power[0]"][0][0]
    hat = pk.cols["PowerHat[0]"][0][0]
    out["alpha_h"] = hat[0][0] * pow(base[0][0], -1, Q) % Q
    return out
