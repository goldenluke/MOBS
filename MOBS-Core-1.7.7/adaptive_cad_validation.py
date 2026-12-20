"""Compatibility entry point for :mod:`tools.adaptive_cad_validation`."""
import runpy


def __getattr__(name):
    from tools import adaptive_cad_validation as module
    return getattr(module, name)


if __name__ == "__main__":
    runpy.run_module("tools.adaptive_cad_validation", run_name="__main__")
