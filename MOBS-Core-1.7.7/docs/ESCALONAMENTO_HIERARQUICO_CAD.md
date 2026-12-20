# MOBS Core 1.7.7 — recursos, recuperação e escalonamento hierárquico

Versão experimental consolidando os itens 1.7.5–1.7.7 sobre 1.7.4. Os motores algébricos e verificadores anteriores permanecem disponíveis. Nenhuma alegação de otimalidade fora do contrato finito abaixo.

## 1. Cgroups v2 (opcional, Linux)

`mobs.cad_managed_workers.create_cgroup(parent, memory_bytes, swap_bytes=0)` cria um subgrupo novo em um pai **previamente delegado** ao usuário, com controlador `memory` habilitado para filhos. Escreve `memory.max`, `memory.swap.max`, `memory.oom.group=1` e confirma os tetos. Valida que o caminho está em montagem cgroup2. `run_managed` e `run_managed_parallel` aceitam `group=...`; o launcher entra em `cgroup.procs` antes de executar `prlimit` e o trabalhador Python. Se o ingresso falhar, o trabalhador CAD não é executado. O supervisor, armazenamento e auditoria a frio ficam fora do grupo. `close_cgroup` só remove grupo desocupado.

`memory.max` limita a memória **contabilizada pelo controlador** (inclui cache de páginas e outros encargos; não é RSS puro nem uma cota em tempo real sem transientes). O antigo RLIMIT_AS continua em vigor. O grupo deve ser dedicado a trabalhadores confiáveis; não é sandbox contra código hostil. O código não altera a montagem nem configura delegação administrativa automaticamente. Não use o cgroup raiz do host como grupo de execução. No ambiente de testes a montagem cgroup2 é somente leitura: `EROFS` na criação do subgrupo. A aplicação física de `memory.max`, o comportamento OOM e o ingresso real de trabalhadores não foram testados nesta sessão. Não há fallback silencioso ao solicitar a criação do grupo.

## 2. Recuperação de reservas

Uma reserva gerenciada possui marca persistente (arquivo exclusivo, nome hash do identificador) e registro transacional `managed_attempts` no mesmo SQLite. O supervisor obtém `flock(LOCK_EX)` antes de reservar. O descritor é herdado pelo launcher e trabalhador com `pass_fds`; o supervisor fecha seu descritor sem desbloqueio explícito, de modo que a exclusão permanece enquanto o filho mantém a mesma descrição de arquivo aberta.

`recover_orphans(db)` tenta `LOCK_EX|LOCK_NB` apenas para reservas ativas gerenciadas e com marcador. Se ocupado, não libera. Se obtido, reconsulta a reserva na transação e encerra a tentativa sem resultado no ledger (classificação histórica `signal`, indicando perda de resultado, **não** prova do sinal real recebido pelo trabalhador). Libera vaga e reserva de memória; os débitos, ações admitidas e a reserva cumulativa de CPU permanecem. `run_managed` executa recuperação oportunista antes de cada admissão. Legados e marcadores ausentes ficam fail-closed; não há daemon de monitoramento. Não remover/recriar os arquivos de marca, fazer rollback do DB, ou usar armazenamento não confiável/NFS. A hipótese é um único host Linux, supervisor e workers confiáveis, com herança do FD preservada por exec.

O controle de queda mata o supervisor após a admissão, observa o lock ainda ocupado e recupera depois da saída do filho. O controle inicial tentou identificar o filho pelo arquivo `/proc/.../children` e falhou; o log foi preservado. O controle final usa a observação positiva de lock ocupado depois de o supervisor ser reaped. O recibo verifica consistência do ledger e resultado, não autentica telemetria física ou posse histórica do lock.

## 3. Recuperação de fatia perdida e migração

`recover_boundary(db, prior_receipt, failed_receipt, limits, target=None, group=None)` exige recibo anterior de estado explícito pausado e recibo posterior de falha no comando que iniciou daquela fronteira. Verifica ambos e a ordem no ledger. Permite retomar ou migrar integral → parcial na fronteira compatível do contrato existente. Nenhum débito anterior é reembolsado. O trabalho parcial não persistido é perdido e pode ser refeito. Não existe serialização/transferência de uma chamada SymPy em execução, estado de threads ou de código C. A CAD local/instrumentada permanece com checkpoints por diário. Este método requer os dois recibos; após perda abrupta de supervisor sem recibo de falha, a reserva pode ser recuperada, mas a retomada do estado salvo deve ser iniciada explicitamente por um novo comando validado. Não há migração ao vivo de operações atômicas.

## 4. Hierarquia de políticas

`cad_hierarchical.option(order, switch_work, restart_work)` define macroestratégia: ordem de rotas, limiar de migração compatível e limiar de reinício. A macro é escolhida no início do episódio segundo contexto `(dimensão, número de blocos de quantificação, classe de orçamento)`. O nível inferior escolhe o tamanho da próxima fatia a cada fronteira observada, usando macro escolhida, rota, fase, saldo e ações restantes em classes logarítmicas. Nenhuma identidade da fórmula ou resultado futuro é fornecido à política aprendida. Os comandos seguem o escalonador admissível de 1.7.4; a política não altera as regras de correção algébrica.

Aprendizagem tabular epsilon-greedy com retornos de Monte Carlo. Opções não visitadas têm prioridade otimista, inclusive em contextos novos no teste; com epsilon zero a política é determinística. O nível superior recebe custo total; o inferior recebe custo restante de cada decisão. Atualização entre episódios, não durante episódio. Probabilidades, índices, semente e digest de snapshots são reproduzidos. `execute_frozen` permite aplicar o modelo verificado a outra instância sem atualizar. Aprendizagem e síntese usam execução CAD lógica, não medição física; implantação aprendida sob supervisão física é futura. Não há teorema de convergência, regret sublinear ou RL hierárquica ótima para POMDP geral.

## 5. Custo de checkpoint e jogo minimax

Para problema i, macro opção o e fatia fixa s, execute a política até conclusão/limite. Conte W (débitos lógicos), A (ações, inclusive interrupções), D (soma dos bytes UTF-8 da serialização canônica dos checkpoints pausados retornados; exclui banco, recibos, custos de I/O e verificação), S (1 se conclusivo). L = W + alpha A + beta D + P(1-S), coeficientes racionais não negativos. O modelo conta proxies, não tempo, RSS ou bytes de disco efetivamente gravados.

Para regret, subtraia da linha o menor L no catálogo. A matriz é recalculada pelo verificador, com cobertura cartesiana das instâncias, macros e fatias declaradas. A LP numérica propõe distribuições mu e lambda. Com D representando a matriz de perdas ou regrets, U = max_i sum_j D_ij mu_j e Lb = min_j sum_i lambda_i D_ij. Para qualquer mistura mu, max_i D_i mu >= lambda D mu >= min_j lambda D_j; para a mistura proposta, U é cota superior. A igualdade racional certifica otimalidade **no catálogo**, não em todas as políticas dinâmicas. Se não fechar, intervalo preservado. O certificado do jogo pode ser exato mesmo quando a penalidade descreve uma resolução inconclusiva. A aprendizagem tem registro auditável, `exact=0` (não prova otimalidade).

## 6. APIs

```python
from mobs.cad_hierarchical import costs, option, learning, execute_frozen, schedule_minimax, verify_schedule
# instances: lista de listas de checkpoint_model com mesma fórmula dentro de cada lista
opts = [option(['integral','partial']), option(['partial','integral'])]
c = costs(action=1, byte='1/1000', failure=1000)
job = schedule_minimax(instances, opts, [1, 4, 16], max_work=150, cost=c, regret=True)
verify_schedule(job)
learner = learning(instances, opts, [1,4,16], 150, cost=c, train_count=len(instances), seed=42)
execution = execute_frozen(learner, new_models)
```

```python
from mobs.cad_managed_workers import create_cgroup, run_managed_parallel, recover_orphans, close_cgroup
# parent = subárvore cgroup2 delegada e habilitada para memory, NÃO raiz do host
# db = ledger inicializado com cad_atomic_budget.create_budget
cg = create_cgroup(parent, 512 * 1024**2)
try:
    receipts = run_managed_parallel(db, commands, limits, max_workers=2, group=cg)
finally:
    close_cgroup(cg)
```

## 7. Controles e limites

`release/evidence/hierarchical_1.7.7/run_controls.py` produz seis trabalhos: cinco jogos exatos e uma aprendizagem reprodutível. O catálogo de seis problemas e 16 políticas tem regret ótimo 12/7 versus 3 determinístico; não há evidência de superioridade universal. O teste congelado de 6 quadráticos após treino em 9 lineares igualou o baseline parcial/16 (98 unidades de custo modelado) e ficou abaixo de integral/adaptativa/4 (135,19). O controle de custo unitário por ação e 1/1000 por byte escolheu custo 921/50 no catálogo de quatro políticas. São famílias sintéticas pequenas; não representam distribuição populacional.

`physical_controls.py` produz controles de crash, concorrência, recuperação e tentativa de cgroup. `verify_physical.py` reexecuta auditoria dos recibos/ledger; não autentica eventos físicos. Testes específicos em `tests/test_cad_hierarchical.py`. A validação geral e a integridade do pacote estão em `release/artifacts/reports/release_validation_1.7.7.json` e `SHA256SUMS`.
