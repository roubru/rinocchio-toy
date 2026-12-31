"""Root compatibility launcher for ``demos.rinocchio_faithful``.

Forwards every command-line argument untouched, keeps stdin/stdout/
stderr and the exit code of the canonical module (``-m
demos.rinocchio_faithful`` is the canonical invocation).
"""
import runpy

runpy.run_module("demos.rinocchio_faithful", run_name="__main__")