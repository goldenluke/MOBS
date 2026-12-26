"""Compatibility entry point for :mod:`tools.selection_obstruction_audit`."""
import runpy


def __getattr__(name):
    from tools import selection_obstruction_audit as module
    return getattr(module, name)


if __name__ == "__main__":
    runpy.run_module("tools.selection_obstruction_audit", run_name="__main__")
