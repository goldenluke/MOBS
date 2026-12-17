# MOBS Core 1.6.66 — Anytime-Valid Statistical Inference

Extensão da 1.6.65 com sequências de confiança simultâneas para inferência de perfis de obstrução da seleção, sob alocação previsível de amostras e parada adaptativa. A camada estatística é conservadora e separada dos certificados algébricos.

- [Fundamentação e contrato](docs/INFERENCIA_SEQUENCIAL_ANYTIME.md)
- [Versão anterior](README_1.6.65.md)
- `anytime_controls.json`: controles sintéticos e certificados por prefixo.
- `release_validation_1.6.66.json`: resultados efetivamente reexecutados e limitações.

Instalação: `python -m pip install dist/mobs_minimax-1.6.66-py3-none-any.whl`.
Reprodução: `python -m mobs.cli selection examples/selection_anytime.json --out /tmp/anytime.json`, `python -S -m mobs.verify /tmp/anytime.json`, `python -m unittest discover -s tests -v`, `python -m mobs.verify reference.json`.
