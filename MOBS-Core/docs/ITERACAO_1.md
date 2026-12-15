# Iteração 1 — aquisição, robustez e planejamento

MOBS 1.1.0. O núcleo não contém adaptadores setoriais. Resultados derivados de estudos especializados devem ingressar somente como contratos matemáticos abstratos, com prova, certificado, regressão e hipóteses explícitas. Os resultados desta revisão não são uma reivindicação de prioridade bibliográfica.

## 1. Aquisição repetida

Para uma linha de distribuição p em m símbolos, r sorteios iid condicionais à linha produzem histograma h de soma r, com probabilidade r!/(prod h_v!) prod p_v^h_v. Condicionado ao histograma, cada ordenação tem a mesma probabilidade, independente da linha. O histograma e a sequência completa são equivalentes como experimentos. A remoção de um sorteio pode ser executada sobre o histograma escolhendo um símbolo proporcionalmente a sua multiplicidade. Portanto, por pós-processamento estocástico, cada perfil cardinal é não crescente com r. O excesso coletivo (diferença de duas quantidades não crescentes) não tem monotonicidade garantida.

Se TV(p_i,q_i)<=t_i, o acoplamento maximal independente dá TV(p_i^r,q_i^r)<=1-(1-t_i)^r. Agregação em histograma não aumenta TV. O evento simultâneo para as linhas originais garante simultaneamente essa consequência para todos os r e todas as subfamílias, sob alvos/escalas fixos. Os raios de TV obtidos de contagens utilizam a cota conservadora já presente no Core (Hoeffding, união de linhas e subconjuntos de categorias, arredondamento racional para cima). A validade depende de alfabeto fixo, amostra iid dentro de cada linha e tamanhos fixados previamente. Não exige independência entre linhas para a união. Não cobre alvos estimados, dependência temporal, viés ou categorias desconhecidas.

## 2. Limites robustos por linha

Fixe J, alvos g_i, escalas s_i>0 e distribuições K_i cuja estimativa é H_i, com TV<=t_i. Seja [l,h] o intervalo dos alvos de J. Truncar ações a esse intervalo não aumenta perdas. Defina e_i=t_i max(g_i-l,h-g_i)/s_i. Para qualquer ação truncada, |L_i^K-L_i^H|<=e_i pela desigualdade de TV para funções limitadas. Com prior dual p e limite D=B_H(p), segue S_J(K)>=D-sum_i p_i e_i, pois o mínimo da perda ponderada verdadeira difere do empírico no máximo dessa soma.

Para a ação proposta a, truncada ao intervalo, defina z_iv=|a_v-g_i|/s_i. Então S_J(K)<=max_i[L_i^H(a)+t_i(max_v z_iv-min_v z_iv)]. A mesma cota superior vale para o risco da ação congelada truncada. Uma ação constante também fornece a cota C_J=max_{i,j}|g_i-g_j|/(s_i+s_j), pois os intervalos [g_i-t s_i,g_i+t s_i] possuem interseção comum exatamente quando intersectam dois a dois. Intersectamos com o intervalo uniforme original, [max(0,D-eta),U+eta], onde eta=max_i t_i (max g-min g)/s_i na família completa. Assim o novo intervalo nunca é mais largo que esse uniforme. A monotonicidade por inclusão permite propagar a maior cota inferior de subfamília ao risco global, e a cota superior global às subfamílias. Todos os resultados valem simultaneamente se todas as cotas de TV valerem. Não resolvemos o problema robusto exato sobre todas as distribuições; obtemos um envelope certificado. A cota constante e a interseção destinam-se ao risco minimax, não ao risco da ação congelada.

## 3. Planejamento discreto

Para orçamento B>=n, custos unitários, n_i>=1 inteiros, objetivo F(N)=max_i w_i t_i(n_i) com w_i=max(g_i-l,h-g_i)/s_i e t_i o raio de TV arredondado. O gerador incrementa a linha de maior cota corrente. O verificador não presume optimalidade desse procedimento: para o valor T encontrado, calcula por busca binária o menor n_i que satisfaz w_i t_i(n_i)<T, ou B+1 se impossível no orçamento. Se a soma mínima excede B, nenhuma alocação estritamente melhor existe. A alocação proposta soma B; portanto é ótima para este objetivo. Para T=0, melhorar estritamente é impossível. O método não otimiza necessariamente erro verdadeiro, custo não unitário ou cobertura adaptativa. A decisão é pré-amostral.

## 4. Referência executada

- 38 trabalhos, 435 certificados primal-dual primários exatos; 34 testes, inclusive perturbações racionais e alterações de certificados. Um trabalho de alocação tem certificado combinatório separado, não contado como primal-dual.
- Aquisição exata: r=1,2,3,4,5; riscos 1/3,1/4,1/4,25/112,125/656. 12 comparações de ordens verificadas. Aquisição com contagens: 9 comparações adicionais.
- Exemplo heterogêneo: intervalo uniforme [2/5,3/5]; novo [49/100,1/2]. Limiar 2/5: inconclusivo antes, acima do limiar depois. Redução de largura de 95% neste exemplo construído.
- Orçamento 3000: [2369,38,593] versus [1000,1000,1000]; raio 0.045941215 versus 0.070710679. Para melhoria estrita, mínimo [2370,38,593] soma 3001. O objetivo é a cota escolhida, não risco real ou tamanho mínimo de amostra universal.
- Com contagens heterogêneas: risco empírico diminui de 0.337838 a 0.074129 quando r passa de 1 a 4. Intervalo robusto passa de [0.303228,0.380571] a [0,0.304107]. Mais observações por decisão podem baixar risco e, ao mesmo tempo, a propagação de erro na distribuição pode limitar a certificação.

## 5. Processo de evolução

Toda proposta recebe: (a) descrição abstrata e caso motivador fora do núcleo; (b) hipóteses; (c) prova ou classificação explícita como heurística; (d) implementação; (e) verificador separado; (f) controles positivos, negativos e regressões; (g) documentação de escopo e limitações; (h) revisão de compatibilidade. Sem validação, permanece experimental fora do núcleo. Testes não substituem prova, validação externa ou revisão por terceiros. Próximas fronteiras: objetivos vetoriais convexos, capacidade global com certificados, perfis aproximados para n grande, incerteza sob dependência. Nenhuma delas é reivindicada como implementada nesta versão.

## 6. Registro de revisão

Durante o desenvolvimento, a primeira execução após a propagação de cotas falhou por reutilização de nome de variável no verificador. Corrigido; todos os testes e a referência foram refeitos integralmente. Mantida compatibilidade de leitura de bundles antigos. Os resultados são sintéticos, sem avaliação operacional ou reprodução externa.
