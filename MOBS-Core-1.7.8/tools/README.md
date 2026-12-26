# Ferramentas de validação

`mobs/` é o código instalável. Os scripts que geram controles sintéticos,
reproduzem comparações ou verificam evidências ficam em `tools/`, agrupados
fora da API de produção.

Execute-os como módulos a partir da raiz do projeto, usando o mesmo ambiente
virtual da suíte:

```bash
.venv/bin/python -m tools.adaptive_cad_validation
.venv/bin/python -m tools.partial_cad_validation
.venv/bin/python -m tools.selection_obstruction_audit \
  release/artifacts/reports/learned_cad_telemetry.json --out /tmp/selection-history.json
```

Os nomes antigos na raiz continuam sendo pequenos pontos de entrada
compatíveis. Eles permitem que os comandos documentados em releases antigas
continuem funcionando, mas a implementação fica em `tools/`.

Quatro scripts permanecem na raiz por estarem vinculados por hashes a
evidências históricas: `internal_cad_controls.py`, `internal_cad_crosscheck.py`,
`prospective_pilot.py` e `verify_prospective_pilot.py`. Não sobrescreva esses
arquivos nem os resultados em `release/evidence/` durante uma nova experiência.
