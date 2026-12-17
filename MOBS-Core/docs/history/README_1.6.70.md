# MOBS Core 1.6.70 — Equational & Local CAD Instrumentation

Extensão incremental da 1.6.69. Instrumentação opt-in da eliminação de quantificadores na CAD equacional e na CAD local, com aquisição de características internas, escalonamento determinístico, limite compartilhado de consultas e replay de certificados.

- [Fundamentação e API](docs/INSTRUMENTACAO_CAD_EQUACIONAL_LOCAL.md)
- [Relatório de validação](release_validation_1.6.70.json)
- [Controles e comparação](release/evidence/internal_routes_1.6.70/)
- [README anterior](README_1.6.69.md)

```bash
pip install '.[cad]'
python -m mobs.cli internal-cad-routes examples/internal_cad_routes.json --out /tmp/routes.json
python -m mobs.verify /tmp/routes.json
python -m unittest discover -s tests -v
python -m mobs.verify reference.json
python -m mobs.release_audit .
```

A certificação reproduz os motores algébricos implementados. Não há garantia de superioridade computacional, aprendizagem das novas políticas, nem validação externa independente. O limite comum é de consultas informacionais, não de tempo/memória nem de trabalho algébrico total. Resultados inconclusivos não são aceitos como conclusivos.
