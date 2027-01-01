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
4. [zero_knowledge.md](zero_knowledge.md) — the Sec. 5.1 blinding mode:
   the blinding algebra, CRS extension, deviations, and the plain
   statement that it hides nothing from an a-part solver.
5. [../demos/README.md](../demos/README.md) — run the demos.
6. [../tests/README.md](../tests/README.md) — run the test groups.
7. [../benchmarks/README.md](../benchmarks/README.md) — measured costs
   of the three paths.

## Source map

The full module-by-module source map lives in
[../rinocchio/README.md](../rinocchio/README.md). In short:

- the protocol implementation package is [../rinocchio/](../rinocchio/README.md)
  (HE layer, Regev-style encoding, shared ring/QRP algebra, the
  nine-element proof engine, and the Stage B extension);
- the demo runners are [../demos/](../demos/README.md)
  (`rinocchio_faithful.py`, `smoke_nine_wire.py`);
- the benchmark is [../benchmarks/](../benchmarks/README.md)
  (`benchmark_stages.py`);
- the pytest groups are [../tests/](../tests/README.md).

## Import-path migration (external Python callers)

The implementation modules moved into the `rinocchio` package; the
demo runners into `demos`, the benchmark into `benchmarks`:

| Old (flat) import | New canonical import |
|---|---|
| `import encoding_bgv` | `from rinocchio import encoding_bgv` |
| `from nine_wire_proof import ...` | `from rinocchio.nine_wire_proof import ...` |
| `import stage_b_client` | `from rinocchio import stage_b_client` |
| `import benchmark_stages` | `from benchmarks import benchmark_stages` |
| (root script) `rinocchio_faithful.py` | `python -m demos.rinocchio_faithful` |
| (root script) `smoke_nine_wire.py` | `python -m demos.smoke_nine_wire` |
| (root script) `benchmark_stages.py` | `python -m benchmarks.benchmark_stages` |
| `python -m stage_b_client` | `python -m rinocchio.stage_b_client` |

Tiny forwarding launchers at the repository root (`rinocchio_faithful.py`,
`smoke_nine_wire.py`, `benchmark_stages.py`, `stage_b_client.py`) keep
the old command lines working; they forward arguments and exit codes
unchanged. External callers of library modules should switch to the
canonical package paths above — there is no shim for every library
module.
