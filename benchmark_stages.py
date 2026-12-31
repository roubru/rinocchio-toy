"""Root compatibility launcher for ``benchmarks.benchmark_stages``.

Preserves the benchmark's arguments, output format and exit code; the
canonical invocation is ``python -m benchmarks.benchmark_stages``.
"""
import runpy

runpy.run_module("benchmarks.benchmark_stages", run_name="__main__")