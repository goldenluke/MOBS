# MOBS Core 1.7.7 — Resource-Aware Hierarchical CAD

Versão experimental consolidada sobre 1.7.4: cgroups v2 opt-in (delegação Linux necessária e teste de enforcement bloqueado neste ambiente), recuperação automática de reservas órfãs gerenciadas, retomada de fatias interrompidas na última fronteira persistida, aprendizagem hierárquica tabular e síntese minimax racional de escalonamento/custo de checkpoints em catálogo finito. Não migra chamadas algébricas atômicas em andamento, não limita RSS puro e não demonstra otimalidade global ou ganho físico de desempenho.

- [Documentação técnica](docs/ESCALONAMENTO_HIERARQUICO_CAD.md)
- [Controles reproduzíveis](release/evidence/hierarchical_1.7.7/)
- [Validação](release_validation_1.7.7.json)
- [README anterior](README_1.7.4.md)

```bash
python -m unittest discover -s tests -p test_cad_hierarchical.py -v
python -m mobs.verify release/evidence/hierarchical_1.7.7/controls.json
```

## Infraestrutura herdada da 1.7.4

Toolkit de pesquisa em perfis de obstruções minimax e otimização certificada. A 1.7.4 acrescenta supervisão Linux de trabalhadores CAD, orçamento atômico persistente em SQLite, execução concorrente e migração adaptativa entre motores. Os limites físicos incluem teto de espaço de endereçamento virtual e CPU por processo, prazo de parede por tentativa e opcionalmente prazo global e reserva cumulativa de CPU. O limite de memória é uma reserva de espaço virtual, não RSS de todo o host; watchdog não equivale a garantia de tempo real. A verificação matemática continua separada da supervisão e da telemetria.

- [Documentação técnica e interfaces](docs/SUPERVISAO_MIGRACAO_CAD.md)
- [Controles lógicos e físicos](release/evidence/supervised_1.7.4/)
- [Validação da versão](release_validation_1.7.4.json)
- [README 1.7.3](README_1.7.3.md)

```bash
python -m mobs.cad_supervisor init /tmp/cad-budget.db --work 1000 --memory 536870912 --workers 2 --cpu-total 120 --wall-total-ms 120000
python -m unittest discover -s tests -p 'test_cad_supervised_migration.py' -v
```

A API `mobs.cad_adaptive_migration` decide retomar, migrar explicitamente um prefixo compatível integral→parcial ou reiniciar uma rota não utilizada. A política é heurística; não há garantia de otimalidade. Consulte a documentação antes de configurar cotas e utilizar os estados persistentes.

## Infraestrutura herdada da 1.7.3

Toolkit de pesquisa em perfis de obstruções minimax, representação, otimização certificada, aquisição informacional e decomposição algébrica cilíndrica.

A versão 1.7.3 introduz um saldo global de trabalho lógico (`CAD.tick`) para tentativas seriais dos quatro motores CAD, checkpoints, migrações explícitas compatíveis e reutilização de primitivas. Cada débito é pré-autorizado e o saldo persiste entre comandos; tentativas descartadas não recebem reembolso. O limite não é um limite físico de CPU, tempo ou memória. A certificação fria e a persistência têm custos separados.

- [Documentação técnica](docs/ORCAMENTO_GLOBAL_CAD.md)
- [Controles reproduzíveis](release/evidence/global_budget_1.7.3/)
- [Relatório de validação](release_validation_1.7.3.json)
- [README da versão anterior](README_1.7.2.md)

```bash
python -m mobs.cad_global_budget run examples/global_budget.json budget.json
python -m mobs.cad_global_budget verify budget.json
python -m mobs.cad_global_budget certify budget.json proof.json
python -m mobs.verify proof.json
```

O exemplo usa orçamento de 40 unidades; a segunda tentativa é interrompida corretamente após gasto total de 39. O limite é válido para uma única linhagem serial, sem concorrência nem rollback deliberado do arquivo. O relatório distingue certificação algébrica, validação do diário e custo lógico.

## Infraestrutura herdada da 1.7.2

A versão 1.7.2 acrescenta dois mecanismos de compartilhamento de conhecimento algébrico: migração de prefixos explícitos compatíveis entre as CAD convencionais e banco persistente de fatorações, sinais e raízes entre os quatro motores. Não promove uma projeção reduzida a integral, não transfere células ou deltas dependentes de estado, e não elimina a verificação a frio. O trabalho lógico do destino permanece integralmente contabilizado.

- [Documentação técnica da transferência](docs/REAPROVEITAMENTO_ESTADOS_CAD.md)
- [Controles reproduzíveis](release/evidence/transfer_1.7.2/)
- [Relatório de validação](release_validation_1.7.2.json)
- [README da versão anterior](README_1.7.1.md)

```python
from mobs.cad_checkpoint import checkpoint_model
from mobs.cad_transfer import build_bank, transfer_from_bank, verify_transfer_job
source = checkpoint_model(dimension=1, formula={"op":"true"}, route="integral")
target = checkpoint_model(dimension=1, formula={"op":"true"}, route="partial")
bank = build_bank(source)
job = transfer_from_bank(bank, target)
verify_transfer_job(job)
```

O exemplo trivial demonstra a interface, não um ganho de reaproveitamento. Os controles quadráticos em `release/transfer_controls.py` demonstram reutilizações efetivas.

## Infraestrutura herdada da 1.7.1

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
