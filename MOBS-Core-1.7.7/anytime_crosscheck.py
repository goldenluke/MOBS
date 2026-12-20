"""Compatibility entry point for :mod:`tools.anytime_crosscheck`."""
import runpy


def __getattr__(name):
    from tools import anytime_crosscheck as module
    return getattr(module, name)


if __name__ == "__main__":
    runpy.run_module("tools.anytime_crosscheck", run_name="__main__")
