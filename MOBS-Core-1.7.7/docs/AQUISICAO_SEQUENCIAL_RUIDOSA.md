# MOBS 1.6.63 — aquisição sequencial ruidosa e inferência conjunta

## Contrato finito

Cenários i, alfabeto finito de vetores de observações x, lei conjunta K_i(x), custos não negativos c_j, perdas terminais L_ia. Cada slot j pode ser consultado uma vez; repetições de uma medição são slots distintos. As observações podem ser correlacionadas, e sua distribuição é exógena às consultas. A perda relativa ao oráculo é L_ia-min_b L_ib. Uma árvore pode consultar j se o orçamento restante permite, ou parar e escolher a. O custo de cada trajetória é limitado por B; não se confunde com limite de tempo CAD.

A recursão enumera vetores de perdas esperadas não normalizadas de cada nó. Uma folha tem componente sum_{x no nó} K_i(x)d_ia. Um nó de consulta soma os vetores dos filhos e eta*c_j*sum_{x no nó}K_i(x). A deduplicação de vetores é válida pois o objetivo e a viabilidade futura dependem apenas desses vetores e do orçamento restante. Consultas constantes no nó são dispensáveis, por custos não negativos. A mistura de árvores puras abrange políticas aleatorizadas com memória perfeita neste problema finito. O jogo resultante é resolvido por LP, com certificação racional de cotas primal e dual; igualdade fecha o ótimo. O verificador enumera as mesmas alternativas, sem otimizador. O limite de enumeração é explícito e falha fechada; não há garantia de escalabilidade. O certificado só vale para a lei declarada, não para uma lei aprendida ou intervenções que alteram a distribuição.

## Kernel desconhecido

Dados contagens categóricas por cenário e amostras limitadas por M em cada estrato (i,x,a). Divide-se alpha em duas parcelas iguais. Para cada família de N coordenadas, escolhe-se inteiro h tal que 2N/2^h <= alpha/2. Hoeffding, e^-h <= 2^-h, e a união dos eventos dão cobertura simultânea. O raio sqrt(h/(2n)) é arredondado conservadoramente em grade racional; perdas são escaladas por M. Para regret, os limites de mu_a-min_b mu_b são obtidos por extremos coordenados excluindo a próprio. Os produtos K*d são não negativos e delimitados por produtos de extremos. O perfil inferior e superior é calculado com kernel artificial uniforme 1/m e perdas m vezes os coeficientes extremos, o que representa exatamente os objetivos delimitadores, não o kernel verdadeiro. A monotonicidade garante cobertura para todo perfil e as diferenças dão limites para excesso coletivo. A ordem crítica inferior requer separação estrita; a superior usa Helly. Os limites podem ser frouxos (até superiores a M); não são ótimos sobre o conjunto conjunto de confiança. Os estratos, tamanhos amostrais e cenários são fixos, com amostragem iid dentro de cada estrato. Não há extrapolação a novas famílias, nem inferência sequencial anytime-valid, nem propagação do kernel desconhecido à síntese de árvores ruidosas nesta versão.

## API e integração CAD

- `mobs.selection_sequential.noisy_acquisition(outcomes,K,costs,losses,budget=...)` e `verify_noisy_acquisition`.
- `unknown_kernel_profile(counts,samples,bound=...)` e `verify_unknown_kernel_profile`.
- `mobs.selection_obstruction.selection_job('selection_obstruction_noisy', ...)` e `selection_obstruction_unknown_kernel`.
- `mobs.acquisition_cad.acquisition_cad_eliminate` extrai apenas as características pedidas pela árvore, registra consulta, custo declarado, sorteio racional fornecido, hash do modelo e ordem de rotas. Contexto não coberto leva ao fallback heurístico.
- `acquisition_cad_after_probe` executa uma tentativa verificada e só consulta a árvore se a tentativa for inconclusiva. O resultado da sondagem não é um certificado de falsidade; o retorno final é submetido ao verificador existente. As APIs usam características sintáticas determinísticas reais, não sensores ruidosos durante CAD. O custo de consulta declarado é abstrato, não o tempo real de CPU. Não há instrumentação dentro de projeção/levantamento, aquisição a cada célula ou orçamento global rígido entre tentativas. O sorteio deve ser fornecido externamente segundo a distribuição uniforme para reproduzir a política mista; o valor padrão zero é um controle determinístico.

## Evidência

`release/artifacts/reports/sequential_controls.json`: 10 trabalhos, 21 certificados, 20 exatos; uma tentativa inconclusiva preservada. Controle de observação binária de acurácia 3/4: risco 1/4, repetição perfeitamente correlacionada 1/4, três independentes 5/32. Com 1000 amostras por estrato e 4000 observações categóricas por cenário, intervalo sintético [580493/3125000,709/2500] para risco verdadeiro 1/4; com uma observação de perda por estrato o limite inferior é zero.

`release/evidence/sequential_1.6.63/`: piloto prospectivo interno em oito instâncias sintéticas da grade paramétrica de duas famílias, três repetições, quatro rotas mais aquisição. Protocolo gravado antes de executar; hashes vinculam código, protocolo, resultados e certificados, não constituem carimbo externo de tempo. 120 execuções, 108 conclusivas e 12 inconclusivas; nenhuma divergência conclusiva. As 120 execuções não são 120 instâncias independentes. A seleção foi congelada a partir de um modelo sintético; não foi treinada ou ajustada aos tempos do piloto. Tempos descritivos, sem garantia de superioridade ou generalização. Validação prospectiva externa independente continua pendente. `python verify_prospective_pilot.py` verifica proveniência e certificados, não mede novamente tempos.

## Reproduzir

`python -m unittest discover -s tests -p test_selection_sequential.py -v`

`python -m mobs.verify release/artifacts/reports/sequential_controls.json`

`python -m mobs.verify reference.json`

`python verify_prospective_pilot.py`

Para repetir as medições, usar cópia de trabalho e remover os arquivos de evidência do piloto antes de `python prospective_pilot.py`; não sobrescrever os dados originais. O replay de CAD usa os verificadores já distribuídos, não formalização externa em assistente de provas.
