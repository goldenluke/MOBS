# MOBS Core 1.6.69 — Minimax Internal Policy Synthesis

Extensão opt-in de síntese minimax das ordenações internas da CAD parcial. Otimiza custo absoluto penalizado ou regret relativo a um catálogo de mapas contextuais. Modo exaustivo enumera todos os mapas estacionários alcançáveis nas instâncias declaradas, sujeito ao limite de execuções; modo catálogo avalia somente políticas fornecidas. Certificação primal–dual racional e replay da matriz de custos. Não constitui otimização global de todas as políticas sequenciais possíveis.

- [Fundamentação e contrato](docs/SINTESE_MINIMAX_POLITICA_INTERNA_CAD.md)
- [Exemplo executável](examples/internal_cad_minimax.json)
- [Relatório de validação](release_validation_1.6.69.json)
- [README histórico da 1.6.68](README_1.6.68.md)

```sh
python -m mobs.cli minimax-internal-cad examples/internal_cad_minimax.json --out /tmp/minimax-cad.json
python -m mobs.verify /tmp/minimax-cad.json
```

O restante deste README descreve a infraestrutura herdada da 1.6.68.

---

# MOBS Core 1.6.68 — Internal CAD Policy Learning

Extensão opt-in da CAD parcial: aprendizagem contextual de ordenação durante a projeção e o levantamento. Mantém as APIs e a referência da 1.6.67. A política não determina a validade matemática nem modifica obrigações de projeção/poda.

- `docs/APRENDIZAGEM_POLITICA_INTERNA_CAD.md`: contrato, demonstração, limitações e API.
- `examples/internal_cad_learning.json`: 34 episódios reproduzíveis (inclui snapshots explícitos).
- `internal_cad_learning_controls.json`: certificados e rastros desses episódios.
- `internal_cad_learning_experiment.json`: 21 instâncias de treino e 11 de teste de família excluída; resultado negativo de eficiência.
- `verify_internal_cad_learning_experiment.py`: auditoria da cadeia de treino e do teste congelado.
- `release_validation_1.6.68.json`: escopo real das verificações executadas nesta versão.

Instalação: `python -m pip install dist/mobs_minimax-1.6.68-py3-none-any.whl` e `python -m pip install sympy==1.14.0` para CAD.

```bash
python -m mobs.cli learned-internal-cad examples/internal_cad_learning.json --out /tmp/learning.json
python -m mobs.verify /tmp/learning.json
python verify_internal_cad_learning_experiment.py
python -m unittest discover -s tests -p 'test*cad*.py' -v
python release/regression_groups_1_6_68.py 0  # repeat for groups 1, 2, 3
python -m mobs.verify reference.json
python -m mobs.release_audit "$PWD"
```

A política usa epsilon-greedy e crédito Monte Carlo por retorno do episódio. Não é síntese ótima de MDP/POMDP, não oferece garantia de regret sublinear e não estabelece aceleração geral. A reprodução algébrica compartilha a infraestrutura CAD existente; não é validação formal externa.
