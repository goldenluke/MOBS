# Contribuindo com o MOBS

## Layout

- `mobs/`: API, motores e verificadores instaláveis.
- `tests/`: regressão unitária; controles sintéticos reutilizáveis ficam em
  `mobs/*_controls.py` para que os testes não dependam do diretório corrente.
- `examples/`: entradas pequenas para a CLI.
- `docs/`: contratos técnicos e limitações de cada extensão.
- `tools/`: geradores de controles, comparações e verificadores de evidências;
  os scripts antigos na raiz são apenas wrappers de compatibilidade.
- `release/`: scripts e evidências de auditoria de releases.

Os artefatos históricos ficam em `release/artifacts/`; a raiz mantém somente
os arquivos de auditoria da distribuição atual. Eles não são módulos de
produção. Novos resultados devem ir para `release/evidence/`,
`release/artifacts/` ou para um diretório de saída fora do repositório.

Os scripts históricos que possuem hashes registrados em evidências permanecem
na raiz (`internal_cad_controls.py`, `internal_cad_crosscheck.py`,
`prospective_pilot.py` e `verify_prospective_pilot.py`). Não os edite para
produzir uma nova variante; crie uma cópia de trabalho em `tools/` ou use uma
saída externa.

## Ambiente de desenvolvimento

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -e '.[test]'
```

O extra `test` instala `sympy` e `z3-solver`, que são necessários para a suíte
completa. O extra `cad` também inclui ambos porque a documentação dessa
extensão usa a regressão completa como validação.

## Testes

```bash
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python -m mobs.verify reference.json
.venv/bin/python -m mobs.release_audit .
```

Para testes rápidos, execute um módulo individual com `-p`, por exemplo:

```bash
.venv/bin/python -m unittest discover -s tests -p 'test_selection_anytime.py' -v
```

Não altere `reference.json`, `verification.json`, `wheel_verification.json` ou
`SHA256SUMS` para fazer um teste passar. Esses arquivos são artefatos de
auditoria e devem ser regenerados pelo fluxo de release quando a implementação
mudar.
