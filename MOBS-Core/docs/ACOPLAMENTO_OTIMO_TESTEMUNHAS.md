# Acoplamento ótimo de testemunhas e coeficientes cardinais robustos — 1.6.17

## 1. Escopo e notação

Mantemos os contratos de árvores finitas, recordação perfeita, estrutura de aquisição e custos comuns, cenários iniciais, ambiguidade admissível de kernels (incluindo famílias persistentes contínuas), e perdas convexas não negativas. O conjunto admissível de decodificadores é o menu exato dominante para perdas poliédricas, ou uma caixa compacta para perdas suaves e euclidianas. A restrição por trajetória é comum. As restrições de custo esperado exigem a correção dual abaixo. Não se presume identificabilidade, prioridade bibliográfica ou dualidade forte para um problema infinito arbitrário.

Fixe um mestre adversarial finito já certificado, com prior de risco lambda_{i,M} não negativo de massa 1 (ou massa zero para fase I), multiplicadores de custo mu_{i,M} >= 0, e B_i >= 0. Escreva lambda_i = sum_M lambda_{i,M}, o_i = B_i sum_M mu_{i,M}. Seja H o conjunto de índices com massa de risco ou de custo positiva, h=|H|. Remover índices fora de H preserva o valor da testemunha: eles não contribuem para risco, custo nem offset. Os índices de kernel são persistentes dentro da avaliação da trajetória; não são reamostrados.

Para cada plano determinístico e (aquisição/parada sem escolher decodificadores) e subconjunto S de H, F_e(S) é o mínimo do Lagrangiano bruto sobre os decodificadores desse plano, com ambos os pesos restritos a S. Seja F(S)=min_e F_e(S), B_e=F_e(H), G=F(H), O=sum_i o_i. Para perdas poliédricas, F_e(S) é calculado exatamente pelo menu dominante e pelas distribuições terminais de cada modelo. F_e é monótono e não negativo, F_e(vazio)=0. Para qualquer política factível em S,

    lambda(S) V(S) >= F(S) - o(S).

Se lambda(S)=0 e F(S)>o(S), S é inviável. O caso lambda=0 é uma testemunha puramente orçamentária.

## 2. Decomposição local, cardinalidade e projeção

Se r é a dimensão efetiva do decodificador, escreva d=r+1. Para perdas separáveis por coordenadas, use d=2. A decomposição balanceada anterior fornece para cada plano e uma medida c_e(T)>=0 sobre suportes 1<=|T|<=d, de massa B_e, tal que

    sum_{T subset S} c_e(T) <= F_e(S) para todo S subset H.

Recordatório da demonstração: em cada folha, agrupe as massas de cenário–modelo pelo cenário original. Escolha um minimizador a* da soma das perdas convexas. Escolha subgradientes por cenário com soma pertencente ao negativo do cone normal do domínio. Decomponha o vetor de coeficientes todos iguais a 1 no cone de equilíbrios; para domínio compacto, acrescente ao equilíbrio a contribuição normal (decomposta em geradores; cada subcombinação continua satisfazendo a condição de mínimo). Cada raio extremo usa no máximo r+1 índices de cenário (contando os geradores normais só pode diminuir esse número). A contribuição local é a soma não negativa das perdas ponderadas no minimizador comum. As contribuições integralmente contidas em S não excedem o mínimo restrito a S; custos são contribuições singleton. Para perdas separáveis em uma caixa, faça o argumento em cada coordenada. A projeção de pares cenário–modelo sobre cenários não aumenta cardinalidade. A lei vale também para classes contínuas por aproximação por mestres finitos (menu finito ou compacidade da classe de políticas em árvores finitas com decodificadores compactos e mistura privada de políticas).

Para G>0, escale cada c_e por G/B_e. Existe um acoplamento de massa total G com essas marginais (por exemplo, produto normalizado). A cardinalidade de sua união é no máximo qd. Esta é a construção da lei uniforme anterior; ela é suficiente, mas não necessariamente ótima.

## 3. Transporte multimarginal com marginais fixadas

Fixe medidas m_e(T)>=0, de mesma massa m<=G, que satisfaçam as capacidades locais. Defina Z(T_1,...,T_q)>=0 e imponha

    sum_{tuplas: T_e=T} Z(tupla) = m_e(T).

Para k<=h, defina b(k,h,s)=C(k-1,s-1)/C(h-1,s-1) se 1<=s<=k, zero se s>k. O objetivo é C_k(Z)=sum_{tupla} Z(tupla)b(k,h,|union_e T_e|). Sua maximização é um LP de transporte multimarginal finito. O dual tem potenciais livres phi_e(T), com sum_e phi_e(T_e)>=b(k,h,|union T_e|), e objetivo min sum_e,T m_e(T)phi_e(T). Ambos são factíveis, e o primal é limitado; dualidade forte finita dá igualdade ótima. Para m=0, a contribuição é zero.

A média combinatória dá a validade da cota: para S uniforme de cardinal k em H, E lambda(S)=k/h para prior de risco de massa 1, E o(S)=k O/h, e Pr(union T_e subset S)=C(k,|union|)/C(h,|union|). Para todo S, sum das massas das uniões contidas em S <= F_e(S) para cada e, pois a marginal e domina a contribuição das tuplas cujas uniões estão contidas em S. Logo

    A_k >= max(0,C_k(Z)-O)   (se todas as subfamílias relevantes forem factíveis).

Se alguma for inviável, a cota finita continua verdadeira em valores estendidos. Para lambda=0, C_k(Z)>O certifica inviabilidade em ordem <=k. Para G>0, C_k(Z)/G é um coeficiente relativo ao certificado bruto G, não necessariamente ao verdadeiro ótimo global. Se o mestre for exato e não houver offset, pode-se interpretá-lo como uma fração do ótimo. Para k>=h a testemunha já cabe em uma subfamília de tamanho h; a monotonicidade propaga a cota.

A otimização usa um LP diferente para cada k; não pressupõe uma única solução que maximize todos os objetivos simultaneamente. O produto é uma solução factível e seu valor é verificado racionalmente; portanto o ótimo com marginais fixadas nunca é inferior ao produto. Exemplo: duas marginais idênticas com massa 1/2 em {1,2} e {3,4}. h=4,k=2. O produto dá 1/6, o acoplamento diagonal dá 1/3, e todo custo de coluna <=1/3, certificando a optimalidade.

## 4. Otimização conjunta e relaxação por união

Em vez de fixar m_e, imponha diretamente, para cada e,S:

    sum_{tuplas: T_e subset S} z_t <= F_e(S), z_t>=0, |T_e|<=d.

Seja a_{e,S,t}=1_{T_e subset S}; c_t=b(k,h,|union T_e|). O LP conjunto é max c^T z sujeito a A z<=b, z>=0, e o dual é min b^T y sujeito a A^T y>=c,y>=0. As linhas S=H limitam a massa a G. Com perdas poliédricas exatas, uma solução de massa G existe pela decomposição local. A otimização de subacoplamentos permite massa menor, pois otimizar o coeficiente de ordem k pode sacrificar massa de uniões grandes.

Para exigir a conservação integral, acrescente 1^T z=G. O dual acrescenta uma variável livre tau, com A^T y+tau*1>=c e objetivo b^T y+G*tau. O verificador confere a igualdade de massa, todas as capacidades e todas as restrições de coluna. Se um ponto factível de massa G não foi certificado pelos empacotamentos locais, este modo é omitido em vez de declarar sua optimalidade.

Relaxação: use diretamente pesos w_U>=0 sobre uniões |U|<=qd, com sum_{U subset S}w_U<=F(S). O objetivo continua sum_U w_U b(k,h,|U|). A projeção de qualquer acoplamento conjunto factível satisfaz essas restrições; logo o ótimo relaxado é >= ótimo conjunto. Nem todo empacotamento de uniões admite levantamento para marginais locais. Uma solução factível dessa relaxação ainda fornece a cota cardinal pela média combinatória; não é chamada de transporte ótimo. Reportam-se os quatro problemas separadamente: produto/marginais fixadas, conjunto com massa livre, conjunto de massa G, relaxação por união. Em cada LP, somente D=U certifica optimalidade do objetivo de transporte/empacotamento. Isso não implica que o risco minimax original esteja fechado.

## 5. Redução efetiva do suporte e do envelope de planos

A lei uniforme para uma testemunha dada pode usar h, não o tamanho ell da família original, porque todos os outros índices têm massa dual zero. Para perdas poliédricas exatas, escolha E' subconjunto dos planos tal que

    min_{e in E'} F_e(S) = min_e F_e(S), para todo S subset H.

A decomposição local e a construção produto podem usar somente E'. A desigualdade de dominância continua válida para o envelope completo. Portanto

    A_k >= max(0,G*b(k,h,min(h,|E'|d))-O).

Isso é um refinamento por testemunha, não a eliminação de ações do problema robusto original. O programa remove planos dispensáveis em ordem determinística, obtendo um conjunto minimal por inclusão, não necessariamente de cardinalidade mínima. Não aplica essa redução aos priors recombinados: um plano que nunca minimiza individualmente uma restrição pode minimizar uma mistura de restrições. Nem aplica a redução a tabelas contínuas inferiores aproximadas.

## 6. Lei harmônica heterogênea

Sem multiplicadores de custo, defina d0=min(d,h). Para alocações inteiras k_e>=d0, sum k_e<=k, a decomposição local e a média sobre subfamílias fornecem para cada plano um prior restrito normalizado cujo valor de Bayes nesse plano é >= B_e*b(k_e,h,d0). Combine tais priors com pesos inversamente proporcionais a esses valores. Cada plano tem a sua própria contribuição garantida, e as contribuições restantes são não negativas. A união dos suportes usa no máximo k cenários. Portanto

    A_k >= max_{sum k_e<=k} [sum_e 1/(B_e*b(k_e,h,d0))]^{-1}.

A programação dinâmica minimiza a soma dos recíprocos exatamente, em aritmética racional. Ela generaliza a lei separada que usa min B_e=G para todos os planos; se os B_e forem heterogêneos, pode ser estritamente maior. Exemplo h=4,d0=2,q=2,k=4, B=(1,3): a cota harmônica é 1/4, contra 1/6 da lei separada antiga. Esse exemplo compara somente as leis harmônicas; a identidade de ordem global fornece uma garantia adicional. A implementação usa a maior cota válida, não presume que uma lei domine todas as outras. Se o orçamento tiver multiplicadores positivos, a lei harmônica é omitida.

## 7. Recombinação de priors adversariais

Para S subset H, considere todas as restrições não vazias T subset S com lambda(T)>0. Normalize tanto lambda quanto mu por lambda(T). Para cada plano, o valor líquido desta restrição é

    A_{e,T} = (F_e(T)-o(T))/lambda(T).

Se pi_T>=0 e sum_T pi_T=1, a mistura dos priors normalizados e dos multiplicadores normalizados mantém massa de risco 1, multiplicadores não negativos e suporte em S. O ínfimo de uma soma de funções lineares de pesos é côncavo. Logo o valor de Bayes líquido do prior misturado é >= min_e sum_T pi_T A_{e,T}. A matriz pode ter entradas negativas devido ao offset orçamentário; a prova não depende de positividade dessas entradas. Assim

    V(S) >= max_{pi in simplex} min_e sum_T pi_T A_{e,T}.

O LP de proposta maximiza essa cota sobre misturas de restrições. O verificador aceita apenas probabilidades racionais de soma 1 e reavalia todos os planos. Também recompõe os pesos por cenário w_i=sum_{T: i in T} pi_T/lambda(T) e avalia diretamente o Bayes de cada plano, com offset reponderado. Essa reavaliação pode fortalecer a cota de Jensen; utiliza-se o máximo entre ambas. Não há novo oráculo de ambiguidade ou novas soluções minimax robustas; existem LPs auxiliares e avaliação de subfamílias, que ainda podem ser exponenciais. A optimalidade global da reponderação sobre todos os priors admissíveis não é reivindicada. Para fase I sem massa de risco, use a transferência de inviabilidade em vez de normalizar por zero.

Controle reproduzível: seis cenários, dois planos determinísticos com partições (2,2,1,0,1,0) e (0,1,1,0,1,2), alvos (0,2,2,2,2,1), escalas (1,2,3,1,3,1), aquisição obrigatória sem penalização. Valor global 1/2; prior global tem quatro cenários ativos. Na terceira ordem, a restrição direta garante 1/3 e a recombinação garante 2/5. O perfil completo tem A_3=1/2; portanto 2/5 é uma cota estrita, não um ótimo local. O coeficiente certificado em relação ao ótimo global exato passa de 2/3 para 4/5.

## 8. Perdas suaves e norma L2

Para uma perda suave ou euclidiana, a malha não é um menu exato. Em cada folha, com massa de risco m(S), perda de Bayes de malha F_grid e erro uniforme de arredondamento delta verificado pelo módulo anterior,

    F_cont >= max(0,F_grid - m(S)*delta).

Somam-se os custos exatamente e melhora-se a cota por suportes afins. Para suavidade, cada suporte é f_x(a0)+grad f_x(a0)^T(a-a0); para L2, cada suporte é u_x^T(a-g_x)/s_x com ||u_x||<=1, usando a raiz superior racional para normalizar a direção ou as direções já verificadas no certificado cônico. O mínimo da soma afim na caixa é calculado exatamente coordenada a coordenada. Tomam-se até 64 âncoras/suportes, selecionados deterministicamente da malha enriquecida e dos certificados anteriores. O máximo das cotas válidas permanece uma cota inferior. Os pesos de risco e custo são os do mestre discreto verificado, que constituem priors e multiplicadores admissíveis no problema contínuo.

Assim construímos tabelas F^-_e(S)<=F_e(S). As restrições do acoplamento e do empacotamento com F^- continuam suficientes para a dominância verdadeira. A lei harmônica e a binomial podem usar valores brutos inferiores (as demonstrações aplicam-se à perda convexa verdadeira), porém a decomposição de massa total de F^- não é garantida. Os resultados de LP são exatos relativamente às tabelas inferiores usadas, não ao ótimo de transporte que seria obtido com tabelas contínuas exatas. O modo algébrico L2 de estados puros não possui mestre adversarial: conserva as cotas cardinais verificadas da versão anterior, sem inventar marginais. A redução de envelope não é usada para tabelas inferiores.

## 9. Implementação e reprodução

`optimal_witness_coupling(model=..., tilt=True)` resolve um problema robusto anterior; alternativamente `optimal_witness_coupling(robust=job)` reusa um trabalho certificado. A função aceita conditional_robust, nonrectangular_robust, multidimensional_robust, divergence_robust, smooth_robust e l2_robust. Em perfis completos, usa uma fonte por ordem, escolhida pela maior cota certificada (inviabilidade tem prioridade); em `profile=False`, só usa o mestre global. Para perdas contínuas seleciona também uma passagem de refinamento com mestre. O campo `levels` combina as cotas anteriores, novos transportes, priors reponderados e limites superiores herdados. `bounds` e `status` preservam o relatório original; `refined_bounds` e `refined_status` refletem as cotas cardinais adicionais.

Arquivos: `mobs/coupling_contract.py` (contrato e avaliação racional), `mobs/coupling.py` (propostas LP), `mobs/verify_coupling.py` (verificação), `mobs/coupling_benchmark.py`, `tests/test_coupling.py` e `examples/coupling.json`. Use `python -m mobs run examples/coupling.json --out novo.json`; `python -S -m mobs.verify novo.json`. O verificador revalida o trabalho robusto inteiro, reconstrói as tabelas e os índices das colunas, checa capacidades, marginais, potenciais, massa total, restrições de coluna, priors, cotas e resumo. Ele não importa NumPy/SciPy.

O solucionador numérico propõe soluções; os certificados são racionais. Em empacotamentos, a massa primal é diminuída uniformemente se necessário para garantir capacidades, e a deficiência dual é corrigida por uma linha que cobre todas as colunas. Para marginais fixadas, a massa residual é completada por transporte exato guloso; as potenciais são corrigidas por constante na primeira marginal. Para massa total G, a proposta recupera um vértice racional pelas restrições ativas, verifica todas as desigualdades e mantém a solução factível anterior se não recuperar; o multiplicador livre corrige a cobertura dual. Igualdade primal-dual é a única condição para declarar exatidão. As cotas de reponderação têm verificação primal (não certificação do ótimo do LP de reponderação).

Limites: até oito cenários para construção explícita, 32 planos, 12.000 colunas e 3.000.000 de células estimadas por LP; permanecem os limites de trabalho anteriores. Se o produto cartesiano for grande, o LP conjunto pode ser omitido; a relaxação por uniões continua disponível. A massa local pode não fechar por limitação numérica. As famílias sem mestre (incluindo certos casos algébricos L2) conservam garantias herdadas. Não se demonstra um algoritmo subexponencial geral nem um coeficiente universal estritamente maior em todos os problemas. A optimalidade do limiar geral é preservada pelos controles extremais. Não há certificação Lean, validação empírica externa ou alegação de novidade bibliográfica estabelecida. As contagens de certificados incluem LPs auxiliares e trabalhos aninhados, não experimentos independentes.
