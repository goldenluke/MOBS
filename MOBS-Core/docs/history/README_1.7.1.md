# MOBS Core 1.7.1 — Explicit Algebraic State Persistence

Toolkit de pesquisa em perfis de obstruções minimax, representação, otimização certificada, aquisição informacional e decomposição algébrica cilíndrica.

A versão 1.7.1 acrescenta um motor de continuação explícita das CAD integral, parcial e equacional convencionais. Persiste polinômios, truncamentos, pares de projeção pendentes, cursores, pilha de levantamento, raízes, células, valores lógicos e contadores. Retoma a partir da próxima transição em vez de executar o prefixo do diário. Não é uma imagem da memória do processo: caches transitórios, objetos de campos numéricos, operações atômicas em andamento e controladores aprendidos não são serializados. CAD local e modalidades instrumentadas continuam utilizando o checkpoint por diário da versão 1.7. A aceitação final exige reprodução a frio.

- [Documentação técnica da persistência explícita](docs/ESTADO_ALGEBRICO_PERSISTENTE.md)
- [Checkpoint por diário (1.7)](docs/CHECKPOINTS_CAD.md)
- [README anterior](README_1.7.md)
- [Controles reproduzíveis](release/evidence/state_1.7.1/)
- [Relatório de validação](release_validation_1.7.1.json)
- [Referência consolidada](reference.json)

## Instalação

```bash
python -m pip install '.[cad]'
```

## Retomada explícita pela CLI

```bash
python -m mobs.cad_state start examples/cad_state.json /tmp/state.json --steps 3
python -m mobs.cad_state resume /tmp/state.json --steps 5
# Repetir até phase=finished.
python -m mobs.cad_state verify /tmp/state.json
python -m mobs.cad_state certify /tmp/state.json /tmp/proof.json
python -m mobs.verify /tmp/proof.json
```

`--verify-prefix` verifica o estado antes da retomada; nesse modo a reprodução a frio é deliberada. Uma execução terminada pode ser inconclusiva. Para CAD local e aquisição instrumentada, use `mobs.cad_checkpoint` (ver README 1.7).

## Testes e auditoria

```bash
python -m unittest discover -s tests -p 'test_cad_state.py' -v
python -m unittest discover -s tests -v
python -m mobs.verify reference.json
python -m mobs.release_audit .
```

Consulte o relatório de validação para distinguir testes efetivamente reexecutados nesta versão, evidência herdada e limitações. Não há garantia de economia de tempo, de memória, ou validação externa independente.
