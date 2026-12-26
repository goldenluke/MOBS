"""Compatibility entry point for :mod:`tools.internal_cad_learning_experiment`."""
import runpy


def __getattr__(name):
    from tools import internal_cad_learning_experiment as module
    return getattr(module, name)


if __name__ == "__main__":
    runpy.run_module("tools.internal_cad_learning_experiment", run_name="__main__")
