# Aquisição adaptativa e inferência populacional da seleção — 1.6.62

## Contrato matemático: árvores de consulta finitas

Cada cenário i possui uma linha de características determinísticas categóricas, uma perda não negativa para cada ação terminal, e os custos não negativos das consultas são conhecidos. A aquisição não altera as perdas terminais. Com regret=True, a perda terminal é d_i(a)=L_i(a)-min_b L_i(b). O objetivo minimiza o pior valor esperado de d_i(a)+eta*sum(c_j), com orçamento B imposto em **cada trajetória** e não em expectativa. Com regret=False, usa-se a perda absoluta. Não se pressupõe acesso à identidade i. A informação inicial é vazia, podendo representar um único bloco de colisão de um contexto preexistente. As árvores conhecem somente as respostas observadas; a família de cenários finitos é conhecida para construir o jogo. Valores de características não observados no catálogo não têm garantia.

Toda árvore pura tem folhas de parada e nós de consulta de característica ainda não adquirida, com um ramo por resposta possível no nó. Remover uma consulta constante não aumenta a perda de nenhum cenário, nem o orçamento. A enumeração recursiva gera todas as escolhas relevantes e combina todas as árvores dos filhos por produto cartesiano. Vetores de perdas iguais podem ser representados por uma única árvore: o objetivo e a viabilidade dependem exclusivamente desses vetores, e a restrição de orçamento já foi imposta durante a construção. O limite de construção conta candidatos examinados, não apenas representantes finais; excedê-lo provoca rejeição, não uma alegação de otimalidade parcial. A mistura ex ante de árvores puras representa as políticas aleatórias com memória perfeita no catálogo finito (a aleatoriedade interna pode ser sorteada antecipadamente). O LP minimax sobre as colunas é verificado pela política primal e pelo prior dual, ambos racionais. O verificador reconstrói o espaço de vetores sem chamar o otimizador. Se houver gap numérico, permanece um intervalo certificado.

O comparador estático sorteia um subconjunto de características antes de observar qualquer resposta, adquire todo o subconjunto e escolhe a ação com base nos valores. Enumeramos todos os subconjuntos viáveis e todos os mapas terminais, deduplicados por perda. Isso inclui misturas aleatórias de planos estáticos. Toda estratégia estática possui uma estratégia adaptativa que a reproduz ou domina (eliminando consultas constantes). Logo V_adapt <= V_static, e o ganho pertence a [max(0,D_static-U_adapt), U_static-D_adapt].

Controle de separação: cenários (g,a,b) em {0,1}³, ação correta a se g=0 e b se g=1, erro custa 100, cada consulta custa 1, B=2, eta=1. A política consulta g e então a ou b, pagando 2 e errando zero. O verificador certifica V_adapt=2 e V_static=53/2; ganho 49/2. Sem garantia fora da matriz sintética.

## Contrato estatístico: perdas esperadas condicionais

O kernel K é conhecido e fixo. Para cada estrato pré-especificado (i,x,a), são observadas N_ix_a>=1 perdas independentes e identicamente distribuídas em [0,M], com N fixado previamente. Não exigimos independência entre estratos para a união de eventos. A população referida é a distribuição de repetição da execução dentro desses estratos; não uma distribuição desconhecida de novas famílias de problemas. K, o alfabeto, os custos-limite e a classe de ações são fixos. Não se admite inferência adaptativa pós-seleção, monitoramento repetido sem correção, amostras censuradas tratadas como tempos completos ou medições correlacionadas dentro de estrato. Para timeouts, pode-se definir previamente uma perda limitada por truncamento e penalidade explícita, distinta do tempo irrestrito.

Se P é o número de estratos, escolhemos o menor inteiro h com 2P/2^h<=alpha. Pela desigualdade de Hoeffding, a probabilidade de alguma média verdadeira escapar dos intervalos é <= 2P exp(-h) <= 2P/2^h <= alpha. O raio adimensional é ceil(G sqrt(h/(2N)))/G, limitado a 1. O cálculo é inteiro; a grade racional G arredonda para fora. Intersectamos com [0,M]. Para regret, se l_a<=mu_a<=u_a, a diferença d_a=mu_a-min_b mu_b tem envelope coordenado exato:

- inferior: max(0,l_a-min_{b != a} u_b);
- superior: max(0,u_a-min_{b != a} l_b).

Uma única ação tem regret zero. Os envelopes são conservadores conjuntamente (as coordenadas de regret podem ser dependentes). A monotonicidade do minimax na perda produz limites usando os jogos dos envelopes inferior e superior. Para cada ordem k, D_k inferior e U_k superior são certificados pelo módulo estocástico 1.6.61. A confiança é simultânea em todos os k e subfamílias sob as hipóteses acima, sem multiplicidade adicional. A ordem unitária de regret é zero por identidade. Para n>=3, o excesso coletivo pertence a [max(0,L_n-U_2), U_n-L_2]. Para n<=2 definimos o excesso zero. Uma desigualdade U_k<L_n estabelece ordem crítica maior que k. Não se infere igualdade populacional a partir de sobreposição; a cota superior dimensional é a de Helly para o kernel fixo.

A contagem `exact` se refere à igualdade primal-dual dos jogos finitos dos envelopes, não à identificação exata do valor populacional. Confiança de 95% é uma propriedade de cobertura do procedimento sob repetição conforme o modelo, não probabilidade posterior de uma afirmação. Os controles de amostras constantes são sintéticos, não dados novos do CAD.

## Histórico CAD

`tools/selection_adaptive_inference_controls.py` extrai as duas instâncias `degree-drop` e `new-cubic-fiber` do arquivo de telemetria herdado, com o mesmo contexto bruto, uma observação por rota e perda truncada e penalizada conforme o contrato anterior (teto 4.000.000 microssegundos). O intervalo inclui zero; ele não oferece confirmação populacional. A escolha retrospectiva do par também impede interpretar o cálculo como teste confirmatório pré-registrado. A origem dos dados é vinculada pelo SHA-256 da telemetria no bundle. O script pode reconstruir o conteúdo a partir da fonte, mas a verificação de um bundle isolado só verifica os dados fornecidos, não sua origem externa.

## API e reprodução

```python
from mobs.selection_adaptive_inference import adaptive_acquisition, verify_adaptive_acquisition
from mobs.selection_adaptive_inference import population_profile, verify_population_profile
from mobs.selection_obstruction import selection_job, verify_selection_job

job = selection_job('selection_obstruction_adaptive',
    features=[[0],[1]], costs=[1], losses=[[0,10],[10,0]], budget=1)
verify_selection_job(job)
```

As duas novas modalidades `selection_obstruction_adaptive` e `selection_obstruction_population` são integradas ao dispatcher central e à CLI `selection`. `release/artifacts/reports/selection_adaptive_inference_controls.json` contém trabalhos verificáveis. `python -S -m mobs.verify release/artifacts/reports/selection_adaptive_inference_controls.json` verifica sem NumPy ou SciPy. Para regenerar os controles, execute `python -m tools.selection_adaptive_inference_controls` num diretório de trabalho contendo a telemetria e sem o arquivo de saída existente. A referência consolidada preserva os trabalhos anteriores. Consulte `release/artifacts/reports/release_validation_1.6.62.json` para o escopo efetivamente reexecutado.

## Limites e próximas etapas

Enumeração exponencial de árvores/planos e de subconjuntos de cenários; não há garantia geral de escalabilidade. Nenhuma aquisição física é executada automaticamente durante o CAD; o módulo sintetiza políticas sobre características categóricas conhecidas no catálogo. Não há observações ruidosas de características, aquisição contínua, custos de consulta aleatórios, compartilhamento de memória ou supervisão de orçamento de CPU. A inferência não estima K, não certifica desempenho em instâncias inéditas, não incorpora inferência de sobrevivência nem dependência temporal. Para testar os achados reais, é necessário pré-especificar o desenho de coleta, repetir todas as rotas sob condições controladas, registrar perdas limitadas e avaliar famílias independentes. Nenhuma destas extensões altera a autoridade dos verificadores matemáticos dos solucionadores CAD.
