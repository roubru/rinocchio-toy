"""Root compatibility launcher for the Stage B worker.

Keeps ``python -m stage_b_client`` working (data-only JSON request on
stdin, JSON-only response on stdout).  The canonical invocation is
``python -m rinocchio.stage_b_client``.
"""
import runpy

runpy.run_module("rinocchio.stage_b_client", run_name="__main__")