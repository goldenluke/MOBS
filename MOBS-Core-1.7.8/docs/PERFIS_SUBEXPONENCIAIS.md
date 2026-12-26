# Perfis cardinais esparsos e algoritmos parametrizados — MOBS 1.6.8

## 1. Objetivo e escopo

O perfil A_k é o máximo, sobre subfamílias J de até k cenários, do risco minimax V(J). Monotonicidade de V implica que basta considerar exatamente k elementos. O objetivo desta extensão é obter todos os n níveis, e não listar os 2^n−1 valores de V(J). Se a saída solicitada contém todos esses valores, o próprio tamanho da saída é exponencial.

A extensão implementa duas famílias de algoritmos: saturação por posto com poda certificada para políticas escalares e densidade hipergáfica parametrizada por uma cobertura do grafo primal. Os módulos antigos não são substituídos.

## 2. Lei de saturação e algoritmo por posto

Sejam I_i as distribuições iniciais, todas sobre o mesmo espaço de estados ocultos, e I a matriz de suas linhas. Para uma política π, o vetor de riscos é I r(π). O processo, perdas, árvore de decisão e admissibilidade estrutural devem ser comuns a todos os cenários. Se as políticas admitem misturas privadas, o conjunto de vetores de risco é convexo (ou podemos tomar seu fecho, sem alterar ínfimos). Para riscos limitados, a dualidade minimax em dimensão finita dá

    V(J) = max_{λ ∈ Δ(J)} inf_π (λ^T I) r(π).

A aplicação de Carathéodory ao fecho convexo das linhas estocásticas, de dimensão afim rank(I)−1, reduz qualquer prior a um suporte de no máximo r = rank(I), preservando λ^T I e o valor de Bayes. Isso mostra A_r = A_n. O argumento se aplica ao horizonte infinito descontado com perdas limitadas, sem exigir que um controlador ótimo tenha memória finita. A lei já está demonstrada na versão 1.6.5; a contribuição aqui é sua utilização algorítmica.

No horizonte finito com custo esperado, o dual possui um prior λ e multiplicadores μ. Compressão cônica independente das massas preserva λ^T I, μ^T I e μ^T B. Para um ótimo finito, a dualidade forte dá uma testemunha de cardinalidade no máximo rank(I)+rank([I B]). Para inviabilidade, a prova de fase I necessita apenas de μ, portanto usa rank([I B]). Se existe inviabilidade estrutural comum, o limite é 1. No horizonte infinito com custo esperado, usamos Helly no espaço projetado de risco e custo de dimensão no máximo 2 rank(I), resultando no limite 2 rank(I)+1, sem supor a existência de um dual ótimo. Para cada t inferior ao valor global, aplica-se Helly às restrições de cada cenário; como o número de subfamílias é finito, obtém-se a saturação por um argumento de limiar. O mesmo argumento vale para valor +∞. Todos os limites são truncados em n.

Se um certificado global efetivamente verificado fecha a lacuna, a união dos suportes de seus multiplicadores pode reduzir ainda mais o limite s. A mesma redução se aplica a uma prova dual de inviabilidade, desde que a massa e o termo orçamentário sejam preservados. Mesmo para um certificado intervalar, o suporte comprimido transfere a cota inferior, mas não prova sozinho saturação exata.

Algoritmo:
1. Resolver uma vez o problema global, verificar a testemunha e determinar s.
2. Para k=1,...,s−1, percorrer subfamílias de exatamente k elementos, com limites explícitos de recursos.
3. A política global certificadamente factível fornece risco por cenário u_i e portanto V(J)≤max_{i∈J}u_i. Se essa cota não supera o incumbente inferior A_k, a chamada ao oráculo é dispensável. Restrições esperadas permanecem satisfeitas sob restrição de cenários. O limite inferior do nível também herda as ordens anteriores.
4. Para k≥s, copiar os limites do valor global, incorporando cotas inferiores já verificadas. Se a busca se interromper, conservar os intervalos das ordens não cobertas. Se um nível alcançar o limite superior global, as ordens posteriores estão determinadas.

O verificador reconstrói o posto, a compressão e a cobertura das ordens escaneadas. Para cada combinação sem certificado próprio, aplica uma cota de política global, se disponível. A presença de um candidato não coberto pode alargar o intervalo, mas nunca criar um ótimo fictício. Ordens não escaneadas recebem a cota global (ou ausência de cota superior) até a saturação. A monotonicidade permite propagar limites superiores para ordens menores.

## 3. Complexidade

Com s o limite estrutural de saturação, o número máximo de chamadas ao oráculo é

    N(n,s) = 1 + Σ_{j=1}^{s−1} binom(n,j).

O termo 1 é o problema global. Para s fixo, N=O(n^{s−1}); se s=1, uma única chamada. Para s=o(n), a cota de entropia binária para a soma de coeficientes binomiais fornece N=2^{o(n)}. Por exemplo, s=O(√n) implica log2 N=O(√n log n). A classificação é quanto ao número de chamadas e ao trabalho combinatório adicional (polinomial por candidato), sem confundir custo da árvore de políticas com n. Para horizonte finito de tamanho explícito, o oráculo é um LP e pode, em princípio, ser resolvido em tempo polinomial na codificação racional; o solver atual usa HiGHS e reconstrução racional, sem promessa de fechamento para toda entrada. Para horizonte infinito, as chamadas são intervalares em geral. Trata-se de uma classe XP no parâmetro s, não de um resultado FPT em s. Quando s cresce linearmente com n, não há garantia subexponencial.

Limites da implementação: 30 cenários; 5.000 chamadas; 100.000 combinações escaneadas; limites estruturais dos modelos anteriores. A estatística `policy_pruned` conta candidatos não resolvidos cujo limite superior global não supera a cota inferior final da ordem escaneada; `unresolved_candidates` conta candidatos omitidos que não satisfazem esse teste local, sem inferir que a ordem final permaneça necessariamente inconclusiva. As contagens de enumeração completa são teóricas, não medições de execução.

## 4. Densidades por cobertura de vértices do grafo primal

Seja H um hipergrafo com pesos c_T≥0 e pesos de vértices w_i>0. Defina

    D_k = max_{1≤|J|≤k} (Σ_{T⊆J} c_T)/(Σ_{i∈J} w_i).

Na realização de hipergrafos (r+1)-uniformes por interpolação da versão 1.2, esse objeto coincide com o perfil minimax. Para hipergrafos de cardinalidades mistas, esta API calcula a densidade combinatória, sem alegar uma realização minimax geral nova.

Suponha conhecida uma cobertura C do grafo primal: cada hiperaresta tem no máximo um vértice fora de C. Denote t=|C|. Para cada S⊆C fixado, definimos

    b(S)=Σ_{T⊆S} c_T,
    a_i(S)=Σ_{T: T\C={i}, T∩C⊆S} c_T.

Para qualquer L⊆V\C, o numerador de J=S∪L é exatamente b(S)+Σ_{i∈L}a_i(S). Não há interação entre os vértices fora de C. Se todos os w_i são iguais, escolher j vértices de maior a_i maximiza o numerador na cardinalidade |S|+j. Uma ordenação por configuração de S fornece todos os prefixos ótimos, e o máximo sobre as 2^t configurações dá as densidades para todas as cardinalidades. Tomando máximos cumulativos, obtém-se D_k. Com testemunhas explícitas, o trabalho aritmético é O(2^t (m+n log n+n²)) (m número de hiperarestas, aridade limitada; n² permite a construção de todos os testemunhos). A memória usada para configurações e testemunhos é O(2^t n+n²), além da entrada. O algoritmo é FPT em t e subexponencial em n quando t=o(n) e demais custos são polinomiais.

## 5. Pesos heterogêneos e busca paramétrica exata

Para testar se D_k≥z, basta testar se existe J não vazio com |J|≤k e

    Σ_{T⊆J}c_T − z Σ_{i∈J}w_i ≥ 0.

Para S⊆C fixado, o objetivo é b(S)−z Σ_{i∈S}w_i mais a soma dos escores a_i(S)−z w_i. Ordenar escores e examinar os prefixos até k−|S|, excluindo o conjunto vazio, fornece a resposta exata. O algoritmo escala separadamente pesos de hiperarestas e de vértices por seus mínimos múltiplos comuns de denominadores, produzindo inteiros C_T e W_i. Os quocientes C(J)/W(J) possuem denominador ≤ W_total. Dois quocientes diferentes distam pelo menos 1/W_total². Bisseção racional, mantendo um testemunho viável no limite inferior e uma cota estrita superior, fecha quando o intervalo tem largura menor que esse valor. Nesse momento, o quociente do testemunho precisa ser o ótimo. O número de iterações é O(log(1+C_total)+log W_total), polinomial no tamanho binário dos pesos. Para todos os k, o custo é O(2^t n² log n · L + 2^t m), mais operações de aritmética racional, com L a soma dos comprimentos binários das duas massas totais. A rotina de verificação não repete a bisseção: em cada z certificado reconstrói os escores e verifica que o máximo não é positivo, além de conferir a igualdade para o testemunho declarado.

Limites de implementação: até 300 vértices, 12 vértices de cobertura, 10.000 hiperarestas de aridade até nove e cotas adicionais de trabalho e tamanho inteiro. A cobertura é fornecida pelo usuário; a rotina verifica sua validade, mas não procura uma cobertura mínima. Esses limites não são parte dos teoremas.

## 6. Barreira geral

Para um grafo simples não ponderado com pesos unitários, D_k≤(k−1)/2. Para k≥2, a igualdade ocorre se e somente se o grafo contém um clique de k vértices: para |J|=j≤k, |E(J)|≤j(j−1)/2, e a igualdade na cota final exige j=k e todas as arestas. Portanto, calcular exatamente D_k sem restrições estruturais é NP-difícil. A realização uniforme de ordem dois transporta essa barreira para a classe minimax correspondente. Isso não prova uma impossibilidade subexponencial incondicional; não se reivindica aqui uma nova cota inferior de complexidade. Para contexto de complexidade parametrizada, ver Chen, Huang, Kanj e Xia, *Strong computational lower bounds via parameterized complexity*, JCSS 72 (2006), 1346–1367, DOI 10.1016/j.jcss.2006.04.007.

## 7. Contratos, auditoria e limites

`mobs.sparse_profile.sparse_profile` suporta os quatro modelos escalares de `adaptive_profile`; a comparação com sequência fixa, a integração com o perfil vetorial adaptativo e a ambiguidade retangular ainda não estão implementadas nesta API. `mobs.cover_profile.density_profile` suporta pesos positivos racionais nos vértices, pesos não negativos racionais nas hiperarestas e uma cobertura válida. Ambos possuem verificador separado sem bibliotecas externas. Nenhum módulo alega validação externa, formalização Lean ou prioridade bibliográfica. A regressão e os controles são abstratos. Um teste de integração inicialmente consultava o nome incorreto de um campo (`density_profile` em vez de `density`) do verificador anterior; o teste foi corrigido para o contrato real.
