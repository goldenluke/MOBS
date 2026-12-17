# MOBS Core 1.6.69 — Síntese minimax da política interna CAD

## Contrato

Cada instância é uma fórmula semialgébrica com dimensão, quantificadores, variáveis livres e limites fixos. A CAD parcial instrumentada de 1.6.67 executa as obrigações algébricas convencionais; a camada nova escolhe apenas as ordenações de projeção (`canonical`, `degree_first`) e levantamento (`zero_first`, `sections_first`, `sectors_first`). O contexto é a função versionada `internal_cad_learning.context` da 1.6.68, que não inclui identidade da instância. Uma política pura é um mapa estacionário de contextos para ações; a política mista amostra um mapa uma única vez antes do episódio. Não há acesso ao futuro nem à identidade oculta da instância. O orçamento de aquisição `max_queries` e os limites da CAD são herdados. Ao esgotar consultas, usa-se a estratégia convencional. `max_runs` limita a busca offline, não é um limite de tempo/memória.

## Otimização

Para cada instância i e mapa j, a execução reproduzível fornece trabalho abstrato W_ij e indicador S_ij de eliminação conclusiva. A matriz de custos é C_ij = W_ij + P(1-S_ij), P inteiro positivo declarado. O critério alternativo de regret de catálogo é D_ij = C_ij - min_j C_ij. Em ambos os casos, escreva M para a matriz selecionada. O jogo é min_p max_i (Mp)_i, p no simplexo dos mapas. O dual é max_lambda min_j (lambda^T M)_j, lambda no simplexo das instâncias. Verificam-se a não negatividade e normalização de ambos os vetores e as cotas L <= V <= U em frações. Igualdade certifica o jogo; ausência de igualdade retorna intervalo. A política é selecionada pelo critério do pior custo esperado, não pelo pior custo de uma realização individual.

A penalidade de falha é uma escolha de modelagem e não uma restrição lexicográfica de conclusão; com P baixo o ótimo pode preferir uma interrupção. Regret zero significa apenas melhor custo penalizado relativo ao catálogo, não certificação da fórmula. Os estados inconclusivos nunca são promovidos a conclusivos. O campo `exact` deste trabalho contabiliza a igualdade do jogo, não o número de fórmulas resolvidas; `conclusive_runs` registra separadamente execuções conclusivas nas folhas.

## Cobertura da síntese

Modo catálogo: lista explícita de mapas; chaves `projection|*` ou `lifting|*` permitem padrões por fase. Chave específica tem precedência. Para contexto não definido, aplica-se a heurística anterior. Não se reivindica otimalidade fora do catálogo.

Modo exaustivo: começa com mapa vazio. Executa todas as instâncias com o mapa parcial e fallback. Se alguma trajetória possui contexto não atribuído, cria um filho para cada ação admissível nesse contexto. Caso contrário, o mapa é folha. Toda extensão total do mapa parcial concorda com a trajetória até a primeira decisão ainda não fixada. A bifurcação cobre todas as extensões possíveis para essa decisão; o argumento vale mesmo quando o contexto foi encontrado em uma instância diferente. Em uma folha, toda extensão do mapa produz as mesmas trajetórias em todas as instâncias por indução sobre as decisões executadas. Logo as folhas cobrem os vetores de custo de todos os mapas estacionários de contexto nos problemas fixos. A enumeração pode produzir vetores duplicados. O limite de consultas é finito, e o limite explícito de execuções encerra a síntese com erro se a cobertura não puder ser completada, em vez de certificar um ótimo sobre uma enumeração parcial. O limite de tamanho do jogo também é herdado (100.000 entradas). A garantia não abrange políticas com memória adicional, mudança de representação, aleatoriedade independente por visita, intervenções que alterem as obrigações ou novas instâncias.

O verificador reconstrói a entrada normalizada, reexecuta a enumeração, compara integralmente as folhas, traços, certificados CAD e matriz de perdas, e verifica as cotas primal-dual sem chamar SciPy. O replay algébrico usa o motor compartilhado; não é prova formal em Lean nem verificação por outro motor. O método não é um algoritmo de aprendizagem e não assume que o contexto seja suficiente para generalização.

## Controle principal

Três fórmulas existenciais x²-1 = 0, > 0 e < 0 geram o mesmo contexto de levantamento. As ações zero, seções e setores produzem a matriz de trabalho [[14,10,22],[22,18,10],[10,22,14]]. A matriz de regret é [[4,0,12],[12,8,0],[0,12,4]]. Com p=(1/4,7/20,2/5) e lambda=(2/5,7/20,1/4), os três custos esperados e as três perdas duais são 29/5; o melhor mapa puro tem pior regret 12. O risco absoluto misto é 79/5 contra 22 do melhor mapa puro. No controle sem consultas, o pior trabalho é 21: a comparação evidencia o custo da aquisição e não deve ser confundida com comparação entre estratégias da mesma classe. Todos os números são unidades abstratas de trabalho. As fórmulas são sintéticas; não demonstram aceleração externa. O controle com orçamento insuficiente certifica perda penalizada 102 com zero execuções conclusivas.

## Uso

```python
from mobs.internal_cad_minimax import internal_cad_minimax, verify_internal_cad_minimax, execute_synthesized, verify_synthesized_execution
job = internal_cad_minimax(instances, exhaustive=True, regret=True, max_runs=1000)
verify_internal_cad_minimax(job)
execution = execute_synthesized(job, instances[0], seed=42)
verify_synthesized_execution(job, instances[0], execution)
```

A função `execute_synthesized` revalida o trabalho de síntese antes de sortear um mapa com pesos racionais. Para uma instância nova, o mapa usa fallback nos contextos desconhecidos e não recebe uma garantia de desempenho fora do catálogo. O verificador de execução reexecuta o sorteio e a CAD.

```sh
python -m mobs.cli minimax-internal-cad examples/internal_cad_minimax.json --out /tmp/minimax-cad.json
python -m mobs.verify /tmp/minimax-cad.json
python -m unittest discover -s tests -p test_internal_cad_minimax.py -v
```

As próximas etapas são separação por oráculo e geração de colunas, políticas com histórico e orçamento no contexto, políticas adaptativas com checkpoints, e validação em famílias externas de CAD. Consulte o relatório de validação para distinguir testes executados nesta versão de registros herdados.
