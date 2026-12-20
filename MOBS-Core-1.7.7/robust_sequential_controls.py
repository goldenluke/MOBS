"""Compatibility entry point for :mod:`tools.robust_sequential_controls`."""
import runpy


def __getattr__(name):
    from tools import robust_sequential_controls as module
    return getattr(module, name)


if __name__ == "__main__":
    runpy.run_module("tools.robust_sequential_controls", run_name="__main__")
