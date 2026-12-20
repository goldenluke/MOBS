"""Synthetic controls for controlled action-dependent observations."""

from pathlib import Path

from .cli import publish
from .selection_obstruction import selection_job


def setup_case(mode="prepare", horizon=2, budget=2, eta=0, uncertain=False):
    alphabets = [["ok"], [0, 1]]
    models = []

    for scenario in range(2):
        group = []
        orientations = [0, 1] if uncertain else [0]
        for orientation in orientations:
            rows = []
            histories = [()]
            for _ in range(horizon):
                next_histories = []
                for history in histories:
                    for query, alphabet in enumerate(alphabets):
                        if query == 0:
                            probabilities = [1]
                        elif mode == "prepare" and any(
                            query_id == 0 for query_id, _ in history
                        ):
                            probabilities = [
                                int(value == (scenario ^ orientation))
                                for value in alphabet
                            ]
                        elif mode == "repeat" and any(
                            query_id == 1 for query_id, _ in history
                        ):
                            probabilities = [
                                int(value == (scenario ^ orientation))
                                for value in alphabet
                            ]
                        elif mode == "destroy" and not any(
                            query_id == 0 for query_id, _ in history
                        ):
                            probabilities = [
                                int(value == (scenario ^ orientation))
                                for value in alphabet
                            ]
                        else:
                            probabilities = ["1/2", "1/2"]

                        rows.append(
                            {
                                "history": [list(item) for item in history],
                                "query": query,
                                "probabilities": probabilities,
                            }
                        )
                        next_histories.extend(
                            history + ((query, value),)
                            for value, probability in zip(alphabet, probabilities)
                            if probability != 0
                        )
                histories = next_histories
            group.append(
                {
                    "losses": [100 * int(action != scenario) for action in range(2)],
                    "transitions": rows,
                }
            )
        models.append(group)

    return {
        "alphabets": alphabets,
        "models": models,
        "costs": [1, 1],
        "budget": budget,
        "horizon": horizon,
        "eta": eta,
    }


def jobs():
    kind = "selection_obstruction_controlled"
    root = "selection/controlled/"
    controls = (
        ("prepare", setup_case()),
        ("one-query", setup_case(horizon=1)),
        ("budget-one", setup_case(budget=1)),
        ("prepare-cost", setup_case(eta=1)),
        ("repeat", setup_case("repeat")),
        ("destroy", setup_case("destroy")),
        ("robust-orientation", setup_case(uncertain=True)),
        ("no-query", setup_case(horizon=0)),
    )
    for name, parameters in controls:
        yield root + name, selection_job(kind, **parameters)


def main(output=Path("controlled_acquisition_controls.json")):
    metadata = {
        "scope": "Synthetic finite controlled-observation controls; no external CAD evidence"
    }
    return publish(output, dict(jobs()), metadata)


if __name__ == "__main__":
    main()
