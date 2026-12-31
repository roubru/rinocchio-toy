"""Root compatibility launcher for ``demos.smoke_nine_wire``.

Canonical invocation is ``python -m demos.smoke_nine_wire`` from the
repository root; arguments, stdio and the exit code pass through.
"""
import runpy

runpy.run_module("demos.smoke_nine_wire", run_name="__main__")