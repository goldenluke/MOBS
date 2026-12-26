# Inferência sequencial válida sob parada adaptativa

## Contrato

Cenários i, contextos x, ações a e limite M > 0 são declarados. O kernel é conhecido ou cada linha é estimada por observações categóricas. Cada estrato de perdas fornece amostras em [0,M] com média condicional constante em relação ao passado disponível, dado o estrato selecionado. Cada linha do kernel tem probabilidades condicionais constantes. A escolha do próximo estrato é previsível (antes da observação); não se exige independência entre estratos. Resultados ausentes de forma informativa, seleção retrospectiva de amostras, drift, mudança de contrato, novas famílias, ou observações com média condicional variável não são cobertos. IID por estrato sob amostragem não informativa é um caso suficiente. Não há garantia de que uma coleta termine com decisão.

## Teorema de cobertura

Se D é o número fixo de coordenadas estimadas, aloque alpha/(D n(n+1)) a cada coordenada e contagem local n >= 1. Seja h_n o menor inteiro não negativo com 2 D n(n+1)/2^h_n <= alpha. Para observações em [0,1], Hoeffding (ou o supermartingale exponencial para incrementos limitados com média condicional constante, parado na n-ésima visita ao estrato) fornece P(|mean_n - mu| > sqrt(h_n/(2n)), n visitas ocorrem) <= 2 exp(-h_n) <= 2/2^h_n. O raio usado arredonda sqrt(h_n/(2n)) para cima em uma grade racional e limita a 1. A comparação inteira usa r^2 >= h_n/(2n), salvo truncamento a 1, que é sempre válido. Para [0,M], multiplica-se por M. Em n=0, usa-se todo o domínio. A união sobre D coordenadas e todos n, com soma telescópica de 1/(n(n+1)) igual a 1, fornece cobertura simultânea >= 1-alpha. A interseção dos intervalos obtidos nos prefixos anteriores também contém os parâmetros no mesmo evento. A prova permite observações adaptativas e tempos de parada finitos, sem afirmar validade condicional ao evento de uma conclusão positiva. Se a interseção se torna inviável, o programa retorna `inconsistent_confidence_set`, não uma conclusão estatística.

## Propagação ao perfil

Para o regret de cada ação a, d_a=mu_a-min_b mu_b=max(0,max_{b!=a}(mu_a-mu_b)). Logo seus extremos em uma caixa de médias são max(0,l_a-min_{b!=a}u_b) e max(0,u_a-min_{b!=a}l_b), com d=0 para ação única. Para o custo absoluto, usa-se a própria caixa. O coeficiente não negativo K_ix d_ixa está entre o produto dos limites inferiores e o dos superiores. Estes tensores são codificados por um kernel artificial uniforme, multiplicando as perdas por m. A monotonicidade do valor minimax e do máximo de subfamílias dá limites para todas as ordens simultaneamente. O limite superior é truncado a M, pois todas as perdas verdadeiras são <= M; a ordem 1 é exatamente zero no regime de regret. Para excesso coletivo, max(0, L_n-U_2) <= Delta <= U_n-L_2. Uma separação U_k<L_n certifica kappa>k; não se infere igualdade de intervalos sobrepostos. A cota dimensional de Helly vale para o espaço de políticas sem acoplamentos.

O otimizador LP propõe políticas e priors. A verificação racional dos dois jogos em cada inspeção certifica os limites computacionais (não os parâmetros desconhecidos). As caixas são conservadoras: não é otimização exata sobre o conjunto conjunto de confiança e não se exige independência entre coordenadas. A solução pode ser um intervalo primal-dual não fechado; o sistema não promove isso a igualdade.

## API

`anytime_profile(n,m,q,events,looks,bound=...,alpha='1/20',K=None,regret=True,threshold=None,target='risk',precision=None,grid=10000,max_subsets=10000)`.
`verify_anytime_profile(...,result=...)` refaz a aritmética e verifica os certificados sem otimizador. `confidence_radius(n,coordinates,alpha,grid)` expõe o raio racional.

`events` é uma lista cronológica de lotes. Um lote é escolhido antes de observar suas amostras; `runs` codifica por comprimento corrido observações iguais sucessivas (não representa uma observação replicada artificialmente). Ex.: `{'kind':'loss','scenario':0,'context':0,'action':1,'runs':[[1,5],[0,2]]}`. Para kernel desconhecido: `{'kind':'kernel','scenario':0,'runs':[[0,3],[1,4]]}`. K conhecido não aceita lotes de kernel. `looks` é uma lista crescente de índices de prefixo incluindo o último lote; zero é permitido. As caixas são atualizadas em todo limite de lote, e os LPs são resolvidos nos prefixos solicitados. O replay encerra na primeira decisão, reportando os lotes não utilizados. Em operação online, o coletor pode enviar o prefixo acumulado a cada nova inspeção; o módulo não controla instrumentos, não coleta dados e não certifica que o protocolo foi realmente seguido.

Ordem de decisão: `above_threshold` se L>tau; `at_or_below_threshold` se U<=tau; `precision_reached` se U-L<=precisão; caso contrário continua. Sem decisão no último prefixo: `sampling_exhausted_inconclusive`. A tolerância é uma escolha do protocolo e não é uma estimativa do parâmetro. Não há garantia de potência ou tamanho esperado de amostra. O método usa alpha-spending conservador, não uma sequência ótima de fronteira iterated-logarithm.

## Escopo dos controles

Os controles sintéticos são transcritos determinísticos e têm valores teóricos conhecidos. Não são novas amostras dos solucionadores CAD nem replicação populacional. A validade probabilística decorre da demonstração, condicionada às hipóteses, e não de uma cobertura medida nesses controles. A extensão trata perfis de seleção estáticos de contexto observado; não estima automaticamente os kernels controlados dependentes de toda a trajetória da 1.6.65 nem sintetiza políticas robustas sobre conjuntos de confiança sequenciais desses kernels.

## Auditoria cruzada complementar

`tools/anytime_crosscheck.py` calcula por recorrência de contagens inteiras a probabilidade exata de qualquer cruzamento da fronteira até 400 observações Bernoulli iid, para cinco valores de p. O resultado em `release/artifacts/reports/anytime_crosscheck.json` é um controle finito, não uma validação empírica, nem substitui a prova da união enumerável. Os valores são muito menores que alpha=0,05, evidenciando conservadorismo nesta família de controles. Os relatórios `release/artifacts/reports/anytime_source_verification.json`, `release/artifacts/reports/anytime_wheel_verification.json` e `release/artifacts/reports/anytime_example_verification.json` correspondem a replays independentes do otimizador.
