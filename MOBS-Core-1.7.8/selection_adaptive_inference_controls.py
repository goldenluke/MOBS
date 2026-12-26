"""Compatibility entry point for :mod:`tools.selection_adaptive_inference_controls`."""
import runpy


def __getattr__(name):
    from tools import selection_adaptive_inference_controls as module
    return getattr(module, name)


if __name__ == "__main__":
    runpy.run_module("tools.selection_adaptive_inference_controls", run_name="__main__")
