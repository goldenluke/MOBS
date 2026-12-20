"""Compatibility entry point for :mod:`tools.learned_cad_experiment`."""
import runpy


def __getattr__(name):
    from tools import learned_cad_experiment as module
    return getattr(module, name)


if __name__ == "__main__":
    runpy.run_module("tools.learned_cad_experiment", run_name="__main__")
