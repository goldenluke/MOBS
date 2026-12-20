# Orçamento computacional global compartilhado — MOBS Core 1.7.3

## Escopo

A API opt-in `mobs.cad_global_budget` controla um único saldo inteiro de trabalho lógico ao longo de uma sequência serial de tentativas CAD. Integra a persistência explícita da 1.7.1 e o reaproveitamento da 1.7.2. Não é um supervisor de CPU, memória ou tempo de parede; não oferece ainda exclusão concorrente, isolamento de processos nem contabilização de verificação a frio. Os contadores locais (`max_work`, `max_cells`, etc.) permanecem ativos. `max_actions` limita a quantidade de comandos de escalonamento aceitos, não o número de operações algébricas.

## Modelo e invariantes

Seja `B` o orçamento inicial inteiro não negativo. Cada chamada a `CAD.tick(n)` no escopo da sessão solicita um débito inteiro não negativo `n`. O medidor autoriza a chamada somente se `n <= B - spent`. A atualização antecede a alteração do contador local. Se o saldo não basta, lança `BudgetStop`, distinto de `CADLimit`; portanto, os fallbacks normais não reiniciam o orçamento global. O saldo pode permanecer positivo quando o próximo débito não cabe. Operações de custo zero são admitidas inclusive com saldo zero. A primeira recusa encerra a linhagem daquela sessão.

Por indução, após cada débito autorizado vale `spent + remaining = B`, `0 <= spent <= B`. Na recusa, não há débito nem incremento no contador local referente à solicitação recusada. Débitos anteriores da mesma fatia são preservados. O estado transitório e novas entradas do banco de uma fatia abortada são descartados; o último checkpoint confirmado permanece disponível para inspeção, mas a sessão esgotada não permite novos comandos. A exatidão do certificado global não é inferida de um resultado anterior retido: em uma interrupção global o resumo final tem `exact=0`.

Cada ação de escalonamento é registrada com o comando integral, rota, trabalho debitado, quantidade de chamadas autorizadas, débito recusado (se houver), saldo, estado do comando, hash do checkpoint ativo e estatísticas de reaproveitamento. A soma dos débitos dos eventos é igual ao saldo total consumido. Cada sessão é um objeto JSON canônico com SHA-256, e pode ser salva atomicamente após qualquer comando concluído. O hash detecta alterações acidentais, mas não constitui prova contra uma alteração que recalcula o hash.

## Regras de contabilização

| Operação | Regra |
|---|---|
| Nova tentativa | Todo `CAD.tick` é debitado, mesmo que uma tentativa anterior tenha concluído. |
| Fallback / subproblemas locais | Todos os medidores CAD internos usam o mesmo saldo por contexto de execução. |
| Retomada explícita | Apenas as novas chamadas a `tick` são debitadas; o trabalho prévio não é repetido. |
| Migração explícita compatível | O prefixo já debitado não é novamente cobrado; vale o contrato restritivo da 1.7.2. |
| Retomada via diário | A reconstrução de fluxo e os `tick` das primitivas registradas são cobrados novamente. |
| Banco de primitivas | As operações reutilizadas conservam o custo lógico de referência, mesmo sem recalcular a primitiva. |
| Esgotamento local | Débitos autorizados, inclusive o débito que dispara um limite local, permanecem gastos. |
| Esgotamento global | O débito que não cabe é recusado. Trabalho anterior na fatia abortada não é reembolsado. |
| Verificação fria | Executada fora do orçamento de busca; deve ser contabilizada separadamente em futura avaliação de custo total. |

O banco é populado por operações puras completas de sessões em modo diário (`factor`, `sign`, `roots`), nunca por resultados externos não verificáveis. As chaves vinculam o ambiente, dimensão, ordenação de variáveis, limites locais e argumentos da primitiva. A migração explícita usa `cad_transfer.migrate_state`, mantendo suas restrições de compatibilidade; a verificação fria do prefixo é feita na auditoria global. Não há transferência de células incompatíveis ou promoção de projeções equacionais reduzidas a integrais.

## API

```python
from mobs.cad_checkpoint import checkpoint_model
from mobs.cad_global_budget import (
    budget_start, budget_advance, run_budget, save_budget, load_budget,
    verify_budget, budget_job,
)

f = {'op': 'atom', 'relation': 'eq', 'poly': [
    {'powers': [2], 'coefficient': '1'},
    {'powers': [0], 'coefficient': '-2'},
]}
a = checkpoint_model(1, f, route='integral')
b = checkpoint_model(1, f, route='partial')
s = budget_start(max_work=50, max_actions=8)
s = budget_advance(s, {'op':'start', 'model':a, 'mode':'journal', 'slice':1000})
save_budget('budget.json', s)
s = load_budget('budget.json')
s = budget_advance(s, {'op':'start', 'model':b, 'mode':'journal', 'slice':1000}, verify_prefix=True)
print(verify_budget(s))
```

`start` substitui a tentativa ativa sem renovar o saldo. `resume` exige uma tentativa pausada. `migrate` exige um estado explícito pausado e um modelo de destino compatível. `slice` limita novas operações do diário ou transições explícitas; o significado depende do modo escolhido. Os modos explícitos suportam CAD integral, parcial e equacional convencionais; o modo diário também suporta a CAD local e as modalidades instrumentadas. Uma sessão com saldo zero ainda pode finalizar transições gratuitas, até que algum débito positivo seja solicitado.

```bash
python -m mobs.cad_global_budget run examples/global_budget.json budget.json
python -m mobs.cad_global_budget verify budget.json
python -m mobs.cad_global_budget certify budget.json proof.json
python -m mobs.verify proof.json
```

A função `budget_advance` retorna um novo snapshot. Use uma única linhagem serial; não bifurque o mesmo saldo. Para arquivos de origem não confiável, use `verify_prefix=True` ou `verify_budget` antes de avançar. A gravação atômica protege a integridade do arquivo, mas não garante débito persistente para operações em andamento no caso de queda do processo, nem impede rollback deliberado para um snapshot antigo. Não há trava entre escritores nem ledger externo antirreplay. Exceções não previstas abortam o comando e não geram um novo saldo auditado: não reinicie silenciosamente a partir do saldo anterior alegando continuidade do orçamento. O limite é rígido somente para débitos lógicos da execução serial que completa ou é interrompida por `BudgetStop`, não para uma máquina física ou uma execução hostil.

## Verificação

O verificador não confia no banco, nos saldos, nos resultados ou nos hashes fornecidos. Reconstrói a sessão inicial, reexecuta a lista de comandos registrados com o mesmo orçamento e compara o objeto inteiro. Depois reproduz a frio o checkpoint ativo com o verificador do motor correspondente. O relatório central retorna `certificates=1`, `exact=1` somente se a tentativa ativa concluiu exatamente e não houve esgotamento global. Uma interrupção é verificável, mas não certifica a verdade da fórmula. A auditoria compartilha os motores e as primitivas algébricas existentes; não é um provador formal independente.

## Evidência

Os controles em `release/global_budget_controls.py` demonstram: dois motores consumindo 35 + 15 unidades; cap 40 recusando o débito 3 após gastar 39; retomada explícita com 15 unidades tanto em execução contínua quanto segmentada; retomada por diário com 17; transferência explícita sem recobrar o prefixo; fallback equacional; limite local seguido de nova tentativa; banco com ou sem reaproveitamento preservando a contabilização; interrupção sem saldo negativo. Os 17 trabalhos adicionados incluem 13 resultados exatos e 4 estados inconclusivos/pausados.

O script `release/global_budget_crosscheck.py` captura as solicitações a `tick` em seis execuções com orçamento suficiente e verifica, por soma inteira independente, o prefixo autorizado em cada cap entre zero e o custo total mais um. Os 226 controles conferem tanto débitos quanto recusas. Essa verificação compartilha o motor CAD e não é uma validação algébrica externa.

## Limites e evolução

O orçamento mede apenas as unidades instrumentadas por `CAD.tick`; custos algébricos não contabilizados, serialização, planejamento local, verificação, caches internos, CPU, tempo e memória podem continuar significativos. Não há garantia de aceleração ou de custo físico total, preempção de operações em andamento, concorrência, nem otimização da ordem das tentativas. O próximo passo (1.7.4) é selecionar migrações adaptativamente com base no saldo restante e em estimativas de custo, preservando o mesmo contrato de admissibilidade e verificação. Supervisão física requer processos isolados e um ledger de reservas durável e atômico.
