# Aprendizagem da política interna — 1.6.68

## Contrato

Para cada chamada de projeção/levantamento elegível, a CAD expõe as características já disponibilizadas pelo controlador da 1.6.67. Uma representação tabular limita contagens a três, usa nível, tipo de quantificador, existência de zero, eventos de degenerescência e seção/setor decisivo anterior. Exclui o identificador do nó pai. A projeção tem ações `canonical`, `degree_first`; o levantamento `zero_first`, `sections_first`, `sectors_first`. Não se permutam variáveis, não se descartam obrigações de projeção, nem se introduzem novas regras de poda. A falta de orçamento usa a estratégia convencional.

Para cada par contexto/ação, mantém-se número N e soma racional S das perdas. O escore é (S+1/2)/(N+1); uma ação sem observações tem escore 1/2. Empates favorecem a heurística de referência e depois uma ordem fixa. A distribuição epsilon-greedy é (1-epsilon) vezes a massa pontual na ação gulosa mais epsilon vezes a uniforme sobre todas as ações admissíveis. As probabilidades são armazenadas como frações; a execução utiliza PRNG Python Random com semente explícita e sorteios discretos `randrange`. É uma simulação pseudoaleatória reproduzível, não uma fonte de aleatoriedade física. O replay recalcula probabilidades, ações e eventos.

A política permanece congelada ao longo de um episódio. Para decisão no contador W_t e contador final W_T, atribui-se perda min(1/2, (W_T-W_t+1)/(2M)) se conclusivo, e 1 se inconclusivo, com escala M positiva. O custo restante inclui trabalho de aquisição. O incremento é aplicado somente à ação executada. A geração produz uma proposta de novo snapshot; `update_internal_policy` só a exporta após replay do episódio, inclusive dos inconclusivos. Não se promove resultado inconclusivo a exato. Snapshots são cópias independentes, não objetos Python imutáveis; hashes registram seu conteúdo.

### Segurança algébrica

A implementação reutiliza InstrumentedCAD e run da CAD parcial. Projeção percorre os mesmos pares, truncamentos e fechos; somente sua ordem muda. Levantamento percorre as mesmas seções e setores, com interrupção apenas pelas regras anteriores de verdade constante ou filho quantificado decisivo. Logo, sob a correção do motor herdado, a política não participa das premissas que justificam o resultado. O verificador recompõe toda a execução e compara canonicamente o certificado CAD, o rastro e os créditos. A verificação é replay algébrico, não prova formal independente da implementação. O contador de trabalho é abstrato, não limite físico de tempo/memória. O custo real de hashing, consulta ao modelo e replay não é medido pelo contador.

### Limites estatísticos

O retorno por decisão é afetado pelas decisões subsequentes; não é estimativa causal isolada do efeito da ação. A compressão contextual pode induzir colisões, o estado não é demonstrado Markoviano e a distribuição de estados depende da política. Não se transfere automaticamente uma garantia de bandit i.i.d. ou de RL. Não há aprendizagem dentro de um mesmo episódio nem atualização do modelo em produção sem chamada explícita. Não há checkpoint ou retomada, nem instrumentação equacional/local. A mesma semente e ambiente compatível permitem replay; não há garantia de comportamento de PRNG entre implementações Python arbitrárias. 

## API

```python
from mobs.internal_cad_learning import (
    snapshot, learned_internal_cad_eliminate,
    verify_learned_internal_cad, update_internal_policy,
)
model = snapshot()
job = learned_internal_cad_eliminate(dimension=dimension, formula=formula,
    model=model, epsilon='1/5', seed=42, max_queries=64, work_scale=1000)
model_next = update_internal_policy(job)
```

## Experimento reproduzível

Treino: 21 instâncias lineares, 27 decisões, sete contextos. Teste congelado: 11 instâncias quadráticas, 16 decisões (cinco em contextos observados). Não são medições temporais, nem validação externa. Todos os 11 resultados concordam com CAD integral, parcial e a heurística instrumentada. Trabalho abstrato: 166 aprendida, 162 heurística, 150 parcial sem aquisição. Células: 25, 23, 25, respectivamente. O desempenho não melhorou. Os resultados não demonstram generalização populacional. O desenho é um controle sintético de transferência entre famílias, sem seleção de hiperparâmetros no conjunto de teste. A lista de casos e os snapshots são públicos e reproduzíveis; não houve pré-registro externo.

A reprodução da cadeia de treino valida continuidade dos snapshots e congelamento no teste; a referência individual verifica cada episódio. A auditoria de release distingue replay novo de evidência herdada.

## Próximos passos

1. Aumentar a diversidade de problemas e registrar estados internos e custos medidos, com grupos independentes.
2. Comparar políticas sob orçamento equivalente e avaliar ablação do custo de aquisição.
3. Representar orçamento restante e histórico, estudar aliasing do contexto e políticas Markovianas.
4. Comparar crédito por retorno com diferenças contrafactuais (replays ramificados), evitando confundir efeito local e desempenho de continuação.
5. Instrumentar a CAD equacional/local e testar checkpoints antes de aprendizagem sequencial global.
