"""Compatibility entry point for :mod:`tools.controlled_acquisition_crosscheck`."""
import runpy


def __getattr__(name):
    from tools import controlled_acquisition_crosscheck as module
    return getattr(module, name)


if __name__ == "__main__":
    runpy.run_module("tools.controlled_acquisition_crosscheck", run_name="__main__")
