"""Compatibility entry point for :mod:`tools.polynomial_average_validation`."""
import runpy


def __getattr__(name):
    from tools import polynomial_average_validation as module
    return getattr(module, name)


if __name__ == "__main__":
    runpy.run_module("tools.polynomial_average_validation", run_name="__main__")
