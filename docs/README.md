# Rinocchio Toy — Documentation Index

[← Back to the project root](../README.md)

## Reading order

1. [../README.md](../README.md) — purpose, limitations, quick start,
   the direct-BGV / Stage A / Stage B comparison table.
2. [protocol.md](protocol.md) — the two schemes, roles, key ownership,
   the three moduli, proof fields vs circuit wires, and the Stage A /
   Stage B statements.
3. [paper-mapping.md](paper-mapping.md) — which paper section each
   module implements, project-specific choices, and unverified
   references.
4. [../demos/README.md](../demos/README.md) — run the demos.
5. [../tests/README.md](../tests/README.md) — run the test groups.
6. [../benchmarks/README.md](../benchmarks/README.md) — measured costs
   of the three paths.

## Source map

### HE layer (BGV-style FHE)

- [../encoding_bgv.py](../encoding_bgv.py) — asymmetric two-component
  BGV: `KeyGen`/`Enc`/`Dec`/`Eval` over `Z_q[X]/(Xⁿ+1)`, relinearization
  switch (`relin_key`, `multiply`), fresh OS-backed randomness for every
  fresh secret.

### Encoding layer (Regev-style, linear-only)

- [../encoding_regev.py](../encoding_regev.py) — `RegevParams` (noise
  budget), `RegevEncoding` (`gen`, `encode`, `decode`, `encode_many`,
  `in_image`), stateless `LinearEvaluator`. No homomorphic
  multiplication — that is what makes the encoding linear-only.

### Shared ring / QRP algebra

- [../encoding_ring_mult.py](../encoding_ring_mult.py) — `CiphertextRing`
  (negacyclic ops, CRT), `RingMultQRP` (gate points, target polynomial),
  `find_qb` (prime `q ≡ 1 mod 2n` search).
- [../circuit_qrp.py](../circuit_qrp.py) — generic ring-circuit compiler
  (`Circuit`, linear-equality compilation through the fixed ONE wire),
  used by the Stage B bridge.

### Nine-element proof engine (Stage A and Stage B share it)

- [../nine_wire_circuit.py](../nine_wire_circuit.py) — the generic QRP
  circuit (`Circuit`, wire roles I/M, `power_degree`,
  `max_quotient_degree`, `stage_a_circuit`).
- [../nine_wire_proof.py](../nine_wire_proof.py) — `NineWireSetup`
  (CRS, blinding factors, `K_bound`), `NineWireProver`,
  `NineWireSession` (designated-verifier checks), `PROOF_FIELDS`.
- [../nine_wire_keys.py](../nine_wire_keys.py) — versioned JSON
  serialization of the public proving package and the private
  verification package, with strict schema validation.
- [../nine_wire_stage_a.py](../nine_wire_stage_a.py) — Stage-A statement
  adapter: `stage_a_setup`, `stage_a_wires`, `open_stage_a_session`.

### Stage B (project extension: proving the relinearization switch)

- [../digit_bridge_circuit.py](../digit_bridge_circuit.py) — byte-range
  bit conditions, native digit reconstruction, comparator, and the
  canonical `digit_views` builder (both ring views of one digit vector).
- [../stage_b_circuit.py](../stage_b_circuit.py) — the composed
  146-gate circuit, `StageBServer`, `open_stage_b_session`, the scalar
  conversion (`stage_b_scalar_constraints`, `to_nine_wire_circuit`).
- [../stage_b_client.py](../stage_b_client.py) — canonical statement
  builder, data-only request/worker transport, `accept_stage_b`
  (verify-before-decrypt with explicit branching, `-O`-safe).

### Demos, tests, tools

- [../rinocchio_faithful.py](../rinocchio_faithful.py) — the four demos
  (see [../demos/README.md](../demos/README.md)).
- [../smoke_nine_wire.py](../smoke_nine_wire.py) — manual Stage-A
  harness (honest roundtrip, tamper rejections, random pairs).
- [../benchmark_stages.py](../benchmark_stages.py) — reproducible
  benchmark of the three paths (see
  [../benchmarks/README.md](../benchmarks/README.md)).
- `test_*.py` — the pytest groups (see
  [../tests/README.md](../tests/README.md)).

### Historical

- `archive/` — earlier exploratory implementations, superseded; not
  imported by any active path.