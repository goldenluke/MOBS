# Aquisição sequencial com observações dependentes das intervenções anteriores

## Contrato 1.6.65

Para cada cenário, uma família finita de modelos ocultos é declarada. A natureza escolhe um modelo fixo antes da randomização da política. Para cada histórico ordenado h de pares (consulta, resposta) e consulta j, o modelo fornece uma lei condicional racional P(y|h,j). O mecanismo pode mudar após uma consulta, inclusive repetição da mesma intervenção; correlação temporal e dependência da ordem são admitidas. Não se presume um vetor conjunto fixo de respostas potenciais para consultas usadas uma única vez. Cada modelo deve fornecer todas as transições alcançáveis sob **qualquer** política admissível; históricos impossíveis podem ser omitidos. Linhas extras válidas, porém inalcançáveis, são ignoradas. A interpretação causal das leis declaradas é uma hipótese do modelo, não uma inferência de dados observacionais.

Para uma árvore determinística T, seu vetor de perdas C(T) possui uma coordenada por modelo. Em uma folha de ação a, o valor é l_i(a)-min_b l_i(b) (regret) ou l_i(a) (custo bruto). Em um nó de consulta j, o valor é eta*c_j + sum_y P_i(y|h,j) C_i(T_y). As consultas repetidas são permitidas, os custos são não negativos e fixos por intervenção, e cada trajetória respeita orçamento B e horizonte H. Parar é sempre admissível. Custos terminais dependem do modelo e da ação, não diretamente do histórico.

### Teorema finito de síntese

Por indução sobre o horizonte restante, a enumeração gera todos os vetores de perda viáveis. A base são as ações terminais. A etapa recursiva combina todas as continuações viáveis de cada resposta possível para cada consulta financeiramente admissível. Respostas de probabilidade zero para todos os modelos alcançáveis podem ser omitidas. Deduplicar vetores iguais de continuação preserva todas as perdas em cada modelo alcançável; combinar vetores por probabilidades e somar custo preserva a igualdade. Logo, a enumeração de vetores distintos é exata. Qualquer política aleatorizada não antecipativa pode ser representada por uma mistura de árvores determinísticas, sorteando antecipadamente a sua aleatoriedade privada; a recíproca também vale. A matriz C de vetores gera o jogo finito min_p max_i (Cp)_i. Por dualidade de PL, o valor coincide com max_lambda min_T sum_i lambda_i C_i(T). Uma mistura e um prior adversarial fornecem limites racionais U e D. A igualdade D=U certifica otimalidade; um gap não nulo produz apenas intervalo. O verificador reenumera a matriz sem otimizador, recalcula ambos os limites e compara todo o resultado canônico. Ele não comprova que o kernel declarado descreve um CAD real.

### Interface

`controlled_acquisition(alphabets, models, costs, budget=..., horizon=..., eta=1, regret=True)` e `verify_controlled_acquisition(..., result=...)` em `mobs.selection_controlled_acquisition`. `models` é lista de cenários, cada um contendo lista de modelos com campos `losses` e `transitions`. Uma transição é `{history: [[query, observation], ...], query: j, probabilities: [...]}`; a ordem das probabilidades segue `alphabets[j]`. Entradas numéricas são inteiros, strings racionais ou Fraction. O resultado inclui certificados, suporte de árvores, modelos adversariais e contadores. O contrato limita horizonte a 8, modelos a 500 e intervenções a 12; limites de estados, árvores, trabalho e matriz são verificados com rejeição em caso de excesso. A enumeração pode ser exponencial; não é uma garantia de escalabilidade.

### Reprodução

- `python controlled_acquisition_controls.py` (remover ou mover a saída preexistente antes de executar)
- `python -S -m mobs.verify release/artifacts/reports/controlled_acquisition_controls.json`
- `python -m unittest discover -s tests -p 'test_selection*.py' -v`
- `python -m tools.controlled_acquisition_crosscheck` (enumeração alternativa integral em 144 pequenos controles)
- `python -m mobs.verify reference.json`

A enumeração alternativa constrói árvores completas antes de avaliar cada modelo separadamente, incluindo ramos impossíveis que são descartados no cálculo. Compara o conjunto de vetores exatos; compartilha a entrada de controle e não constitui revisão externa. Os controles sintéticos demonstram separações possíveis e não estabelecem efeito causal ou velocidade na execução CAD. A validação prospectiva externa, a inferência de kernels controlados, o adversário adaptativo, custos dependentes de histórico e a aquisição dentro do CAD continuam fora do escopo.
