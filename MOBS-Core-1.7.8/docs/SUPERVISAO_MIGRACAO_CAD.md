# Supervisão física, orçamento atômico e migração adaptativa — 1.7.4

## Contrato e escopo

O trabalho lógico é o contador `CAD.tick` herdado. A nova camada utiliza SQLite em um único host, em armazenamento local confiável, com transações `BEGIN IMMEDIATE` e `synchronous=FULL`. Cada débito é confirmado antes de a operação correspondente prosseguir. Não há reembolso de trabalho debitado, inclusive após morte do processo. A tentativa pode perder seu estado parcial sem recuperar os débitos. A reserva da vaga e do espaço de endereçamento permanece ativa se o supervisor morrer: a política é falhar fechada, não liberar recursos cuja utilização ainda não foi encerrada. Não há recuperação automática de reservas órfãs. O banco não é um sistema distribuído nem protege contra administradores que o substituem ou modificam diretamente.

### Invariantes

Para o prefixo de eventos confirmados, com orçamento de trabalho `W`, débitos aceitos `w_j`, tentativas ativas `A(t)` e limites de espaço de endereçamento `m_j`, vale

```
0 <= sum(w_j) <= W
sum(m_j for j in A(t)) <= M
len(A(t)) <= N
sum(cpu_cap_j for j admitted) <= C  # quando C é configurado
```

A prova é indutiva: a admissão e cada débito são serializados pela transação exclusiva de escrita; a atualização e o evento são gravados na mesma transação. A recusa não debita trabalho. A finalização só libera a reserva simultânea de memória/vaga depois que o supervisor recolhe o processo. A reserva de CPU é cumulativa e conservadora: cobra o teto inteiro de segundos por tentativa, não o tempo observado, e nunca reembolsa a parcela não usada. Uma tentativa que recebe recusa de débito não pode continuar a debitar. A soma do trabalho continua válida mesmo quando outras tentativas ainda podem realizar operações menores. O replay inteiro de `audit_snapshot` reconstitui a tabela de tentativas a partir dos eventos e verifica essas desigualdades em cada prefixo.

## Supervisão Linux

`prlimit` (util-linux) aplica `RLIMIT_AS`, `RLIMIT_CPU` e `RLIMIT_CORE=0` antes do `exec` do interpretador trabalhador. O filho reafirma seus limites. Cada tentativa executa em um processo isolado; o supervisor aplica um prazo monotônico e encerra o grupo de processos no timeout. O trabalhador também arma um temporizador `ITIMER_REAL`. Um prazo global opcional, iniciado na criação do banco, persiste entre tentativas e processos; a admissão recusa novas tentativas depois do prazo ou em outro boot do Linux. O prazo inclui o tempo ocioso. O orçamento global de CPU opcional limita a soma das reservas, em segundos inteiros.

`RLIMIT_AS` limita o espaço de endereçamento virtual de cada trabalhador, não é um medidor nem um limite exato de RSS agregado. A soma das reservas limita os tetos de espaço virtual dos trabalhadores CAD, assumindo um processo por tentativa. Os motores CAD atuais não criam filhos; não é uma sandbox para programas arbitrários, nem isolamento de árvore de processos por cgroups. O supervisor, validação de entrada, SQLite fora dos filhos, armazenamento e verificação fria não integram as cotas de memória e CPU dos trabalhadores. Os prazos de parede são watchdogs, não garantias de tempo real: o escalonador do SO, a criação de processos e a limpeza podem introduzir atraso. `SIGKILL` não identifica inequivocamente a causa da morte; o retorno é `signal`, não um diagnóstico infalível de CPU. A garantia física vale apenas para a execução supervisionada no Linux e depende da aplicação dos limites pelo SO. Cgroups v2/RSS agregado e validação em outro ambiente ficam pendentes.

## Migração adaptativa

As decisões são funções do catálogo, histórico observado e saldo. A política determinística é deliberadamente simples e auditável, não aprendida nem ótima:

1. Começar pela primeira rota do catálogo.
2. Ao observar trabalho suficiente em CAD integral com quantificadores, tentar migração explícita para CAD parcial convencional apenas em um prefixo compatível (átomos, projeção integral ou fronteira de levantamento ainda não explorada). A ordenação de variáveis deve coincidir.
3. Se a rota retorna inconclusiva, sofre uma interrupção física ou ultrapassa o limiar de trabalho configurado em um estado pausado, tentar a próxima rota não utilizada. Essa mudança é um reinício seguro, não uma transferência de células. O banco de primitivas de tentativas por diário pode ser compartilhado entre reinícios por diário.
4. Caso contrário, retomar a rota atual. Encerrar ao obter resultado conclusivo, atingir o limite de ações, esgotar o saldo, atingir prazo ou não possuir outra rota.

O catálogo exige o mesmo problema e os mesmos limites algébricos. As rotas integral, parcial e equacional convencionais podem usar estado explícito; a local e as instrumentadas usam diário. A política automática só realiza transferência explícita integral→parcial; não promove projeção equacional reduzida e não migra levantamento já iniciado. O restante da compatibilidade permanece disponível pela API `cad_transfer` anterior. A concorrência é entre tentativas independentes; a migração adaptativa é serial por linhagem, podendo compartilhar o banco de recursos com outras tentativas. Não há transferência de estado em voo entre trabalhadores concorrentes.

## APIs

```python
from mobs.cad_atomic_budget import create_budget, snapshot, audit_snapshot
from mobs.cad_checkpoint import checkpoint_model
from mobs.cad_supervisor import start_command, run_parallel, verify_receipt
from mobs.cad_adaptive_migration import configuration, run_supervised, verify_supervised

formula = {"op": "atom", "relation": "eq", "poly": [
    {"powers": [2], "coefficient": "1"},
    {"powers": [0], "coefficient": "-2"},
]}
models = [checkpoint_model(1, formula, route=r)
          for r in ("integral", "partial", "equational", "local")]
limits = dict(memory_bytes=256 * 1024**2, wall_ms=30000, cpu_seconds=8)
create_budget("cad-session.db", max_work=1000, max_actions=30,
              max_memory_bytes=512 * 1024**2, max_workers=2,
              max_cpu_seconds=200, max_wall_ms=120000)
# Alternativa A: tentativa independente por rota, concorrente.
receipts = run_parallel("cad-session.db", [start_command(m, "journal", 1000)
                        for m in models], [limits] * 4, max_workers=2)
ledger = snapshot("cad-session.db")
for receipt in receipts:
    verify_receipt(receipt, ledger)
# Alternativa B: continuar com o saldo disponível, em uma linhagem adaptativa.
run = run_supervised("cad-session.db", configuration(models, slice=2), limits)
verify_supervised(run)
```

A API não reinicializa um banco existente. Para uma sessão nova, use outro caminho. `run_logical(configuration, max_work)` fornece o controle portátil de síntese/escalonamento heurístico, sem relógio ou SQLite; `verify_adaptive_job` reproduz a política e verifica os estados retornados. Não se deve usar esse controle como prova de que os limites físicos foram aplicados.

## Certificação em camadas

A referência consolidada inclui os controles lógicos determinísticos. As evidências físicas têm recibos e logs separados. `verify_receipt` vincula a tentativa, os limites, o comando e a saída ao diário atômico, reexecuta a etapa sem limite físico e compara a sequência de débitos e o estado; verifica a frio o prefixo e o estado final. Uma tentativa interrompida não retorna certificado algébrico. O auditor portátil verifica consistência do diário, não autentica timestamps, sinais do SO, identidade do processo ou consumo físico real. A reprodução matemática usa os verificadores CAD existentes e não é uma validação externa por outro motor.

## Reprodução

```bash
python -m unittest discover -s tests -p 'test_cad_supervised_migration.py' -v
PYTHONPATH=. python release/adaptive_migration_controls.py --controls-only
PYTHONPATH=. python release/supervised_migration_controls.py
python -m mobs.verify release/evidence/supervised_1.7.4/controls.json
PYTHONPATH=. python release/supervised_migration_controls.py --verify release/evidence/supervised_1.7.4/physical_controls.json
```

As medições físicas são controles internos Linux, não um benchmark de aceleração. A comparação 35→15 unidades de trabalho no controle quadrático não inclui custos de supervisão, SQLite, criação de processos ou reprodução a frio. Não implica vantagem geral da migração.
