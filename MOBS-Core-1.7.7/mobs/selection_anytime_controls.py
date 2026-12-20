"""Synthetic controls for the anytime selection experiments.

The controls are deterministic transcripts.  They are kept in the package so
tests and installed users do not depend on the current working directory.
"""

from fractions import Fraction as Q
from pathlib import Path

from .cli import publish
from .selection_obstruction import selection_job


def loss(scenario, context, action, value, runs):
    return {
        "kind": "loss",
        "scenario": scenario,
        "context": context,
        "action": action,
        "runs": [[value, runs]],
    }


def kernel(scenario, runs):
    return {"kind": "kernel", "scenario": scenario, "runs": runs}


def case(mode="pair", unknown=False):
    scenarios = queries = 3 if mode == "collective" else 2
    contexts = 2 if unknown else 1
    events = []
    looks = [0]

    for count in (10, 90, 900, 9000):
        for scenario in range(scenarios):
            if unknown:
                events.append(
                    kernel(scenario, [[scenario, 3 * count], [1 - scenario, count]])
                )
            for context in range(contexts):
                for action in range(queries):
                    if mode == "collective":
                        value = int(scenario == action)
                    elif mode == "zero":
                        value = 0
                    else:
                        value = int(scenario != action)
                    events.append(loss(scenario, context, action, value, count))
        looks.append(len(events))

    return {
        "n": scenarios,
        "m": contexts,
        "q": queries,
        "events": events,
        "looks": looks,
        "bound": 1,
        "K": None if unknown else [[1]] * scenarios,
        "threshold": "1/10",
        "target": "collective_excess" if mode == "collective" else "risk",
    }


def specs():
    yield "pair-positive", case()
    yield "collective-positive", case("collective")
    yield "small-risk", case("zero")
    yield "unknown-kernel", case(unknown=True)

    insufficient = case()
    insufficient.update(events=insufficient["events"][:4], looks=[0, 4])
    yield "insufficient", insufficient

    precision = case()
    precision.update(threshold=None, precision="1/10")
    yield "precision", precision

    empty = case()
    empty.update(events=[], looks=[0])
    yield "no-observations", empty


def main(output=Path("anytime_controls.json")):
    jobs = {
        f"selection/anytime/{name}": selection_job(
            "selection_obstruction_anytime", **parameters
        )
        for name, parameters in specs()
    }
    metadata = {
        "scope": (
            "Synthetic deterministic transcripts; coverage conditional on stated "
            "sampling assumptions, not population validation"
        )
    }
    return publish(output, jobs, metadata)


if __name__ == "__main__":
    main()
