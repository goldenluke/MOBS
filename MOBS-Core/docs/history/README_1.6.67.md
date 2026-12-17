# MOBS Core 1.6.67 — Internal CAD Feature Acquisition

Extensão opt-in da CAD parcial para aquisição de características durante projeção e levantamento, com orçamento global de consultas, ordenação adaptativa e replay algébrico. Preserva as APIs e os trabalhos históricos da 1.6.66. Não modifica as regras de aceitação matemática dos motores existentes.

- `docs/AQUISICAO_INTERNA_CAD.md`: fundamentação, escopo, limites e API.
- `examples/internal_cad_acquisition.json`: 23 controles reproduzíveis.
- `internal_cad_controls.json`: certificados dos controles.
- `internal_cad_comparison.json`: comparação com CAD parcial padrão.
- `release_validation_1.6.67.json`: resultados realmente reexecutados, com escopo explícito.
- `README_1.6.66.md` e anteriores: documentação histórica.

Instalação (Python >= 3.11): `python -m pip install dist/mobs_minimax-1.6.67-py3-none-any.whl` e `python -m pip install sympy==1.14.0` para CAD.

```bash
python -m mobs.cli internal-cad examples/internal_cad_acquisition.json --out /tmp/internal.json
python -m mobs.verify /tmp/internal.json
python -m unittest discover -s tests -p 'test_internal_cad_acquisition.py' -v
python -m mobs.verify reference.json
python -m mobs.release_audit "$PWD"
```

A política é uma heurística, não uma política minimax globalmente ótima. Os certificados são replays sob os contratos dos motores; não são validação formal externa nem demonstração de aceleração.
