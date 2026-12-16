# Comparadores com memória ilimitada

MOBS Core 1.6.38 — desenvolvimento matemático e contrato computacional.

## 1. Escopo e convenções

Considera-se um POMDP finito de perdas em [0,1], com kernel conjunto M_a(x;o,y), distribuição inicial conhecida e ações escolhidas a partir do histórico observável (ações e observações anteriores). A perda não constitui uma observação adicional. Uma política geral é uma sequência de kernels de decisão sobre históricos, incluindo aleatorização privada. O comparador conhece o modelo ou a regra adversarial fixada, mas não recebe seu estado oculto. O controlador avaliado continua em um menu explicitamente fornecido. Não há orçamento de aquisição neste módulo; outros módulos conservam seus contratos anteriores.

Dois objetivos do comparador são distinguidos:

- Descontado normalizado: C_beta = inf_pi (1-beta) E sum_{t>=0} beta^t c_t, 0<beta<1.
- Médio: C_avg = inf_pi limsup_T E[sum_{t<T} c_t]/T.

O segundo não exige a existência de um limite realizado. A síntese de cauda deste módulo usa a diferença entre o ganho limite do controlador finito e o **escalar** C_avg; a comparação aleatória de duas trajetórias com um oráculo ilimitado é uma construção distinta, certificada para a subclasse passiva da seção 6. Não confundir custo normalizado com a soma descontada não normalizada da versão 1.6.37.

## 2. Teorema 1 — Redução endógena

Fixe uma regra causal de memória K finita, conhecida pelo comparador. O estado pré-ação é (x,k). Para cada ação a, seja s_i(k,x,a) a probabilidade de escolher o regime i (na regra antecipada omite-se a; quando não há informação física omite-se x). Seja w_l(k,x,a,i,o,y) a probabilidade de atualizar a memória para l, omitindo x,y quando apropriado. Então

    M'_a((x,k);o,(y,l)) = sum_i s_i(k,x,a) M_{i,a}(x;o,y) w_l(k,x,a,i,o,y)
    c'_a(x,k) = sum_i s_i(k,x,a)c_{i,a}(x)

A distribuição inicial é o produto das distribuições física e adversarial especificadas pelo contrato anterior. A soma das linhas é um por normalização dos três kernels. Por indução no histórico, as leis conjuntas do histórico observável e (x,k) são preservadas para toda política, inclusive dependente de todo o histórico. Pela torre da esperança, os custos esperados coincidem em cada horizonte. Isso prova a preservação dos dois objetivos esperados. Para controladores finitos, a diferença entre a perda efetiva e a média condicional em (x,k,j) é uma sequência de diferenças martingais limitadas; dividida por T, sua soma converge quase certamente a zero. Por isso os ganhos limites também são preservados. Não se preserva em geral a distribuição da soma descontada realizada; este módulo não aplica a redução de médias a esse critério de cauda.

## 3. Teorema 2 — Certificação do oráculo descontado irrestrito

Para b=beta e uma massa de estados v não normalizada, defina o operador

    (F f)(v) = min_a [(1-b) v.c_a + b sum_o f(v M_{a,o})].

O custo é homogêneo em v; a massa zero tem custo zero. Seja G o vetor ótimo do MDP que observa integralmente o estado oculto. Seu valor em cada estado é menor ou igual ao de qualquer política observável, por inclusão das classes. Seja H(v)=min_j v.q_j, onde q_j são os valores descontados de controladores de continuação admissíveis, incluindo todas as ações constantes e todos os nós iniciais de um menu de controladores fornecido. Cada q_j resolve (I-bP_j)q_j=(1-b)r_j. H é atingível escolhendo um índice a partir da crença condicional ao histórico; nenhuma informação física adicional é disponibilizada.

Aplicando F H vezes (aqui H inteiro é o comprimento do prefixo),

    D_H = F^H(v -> v.G)(mu), U_H = F^H(H)(mu).

Por indução de Bellman e monotonicidade, D_H <= C_beta <= U_H. Para qualquer massa v, a diferença entre os limites terminais está entre zero e sum(v). A indução e sum_o mass(vM)=mass(v) dão U_H-D_H <= b^H. O vetor G é calculado por enumeração completa de mapas estacionários determinísticos quando há no máximo 4096 mapas. A teoria de MDPs finitos garante que uma política estacionária determinística é simultaneamente ótima para todos os estados no critério descontado. Acima do limite, usa-se a menor perda unitária como vetor inferior; a mesma prova permanece válida. A política de prefixo e continuação superior é reconstruída em aritmética racional. Ramos de probabilidade zero recebem uma extensão arbitrária admissível. A cota converge teoricamente quando H cresce; o software não promete superar o limite exponencial de trabalho.

## 4. Teorema 3 — Certificação para média sem desconto

Calcule o ganho por estado de cada controlador de cauda mediante classes recorrentes, probabilidades de chegada e equações de Poisson. Um prefixo de comprimento finito tem contribuição assintótica zero; logo a recursão do teorema 2, agora sem custo imediato e sem desconto, fornece o custo médio exato do melhor prefixo seguido de uma cauda do menu. Isso é uma cota superior para C_avg.

Para a cota inferior, use o MDP plenamente observável. Em um MDP finito de custo médio existe um seletor estacionário determinístico ótimo simultaneamente para todos os estados. A cota também vale para políticas de histórico arbitrário: pode-se usar o limite de valores descontados normalizados do MDP plenamente observável (igual ao ganho ótimo médio; há número finito de seletores estacionários), e a desigualdade Abel-Cesàro: o limite superior das médias de Cesàro de uma sequência limitada domina o limite superior de suas médias de Abel. Depois de um prefixo finito, as distribuições dos históricos são fixas; o mesmo argumento de Abel aplicado aos custos esperados condicionais, com número finito de históricos, dá a cota pela média dos ganhos plenamente observáveis. Minimizá-la sobre os prefixos admissíveis é uma relaxação válida. Se a enumeração ultrapassa 4096 mapas, a menor perda unitária ainda é válida. Não existe neste módulo uma garantia de convergência em geral para a média sem desconto. Uma cota superior proveniente de um controlador de cauda pode ser melhorada por teoremas especiais, sem declarar que o próprio controlador finito atinge esse valor.

## 5. Teorema 4 — Oráculo irrestrito para tipos passivos estáticos

Se X permanece fixo e, dado X=x, as observações são IID com lei p_x, independente da ação, particione os tipos de massa inicial positiva em classes E de igualdade de p_x. Escreva w_E=sum_{x in E} mu_x. Mesmo sabendo E, a informação disponível não distingue os tipos dentro dela: a distribuição condicional dos tipos é sempre mu_x/w_E. Logo a melhor perda esperada por etapa, com o auxílio de um oráculo que revela E, é min_a sum_{x in E} mu_x c_a(x)/w_E. A soma ponderada é uma cota inferior para qualquer política.

Para obter igualdade, mantenha as contagens observacionais ou as massas posteriores exatas das classes, e selecione a classe de maior massa posterior. Escolha sua ação ótima, com desempate fixo. Em uma classe verdadeira E, para toda classe distinta F de massa positiva, a razão de verossimilhança F/E converge quase certamente a zero. Se F atribui zero a um símbolo de probabilidade positiva sob E, esse símbolo aparece quase certamente e elimina F; nos demais casos, a lei forte dá taxa logarítmica negativa -D_KL(p_E||p_F)<0. Como há número finito de classes, a seleção da classe verdadeira é eventualmente permanente. Por convergência dominada, o custo esperado médio converge ao valor inferior. Portanto

    C_avg = sum_E min_a sum_{x in E} mu_x c_a(x).

A política também tem ganho realizado limite c_{a_E}(X); sua lei exata é obtida agrupando os tipos com ganhos iguais. `PassiveHistoryComparator` atualiza massas racionais sem limite pré-fixado de horizonte; o número de bits pode crescer. `history_action` é uma interface de consulta por contagens, com limite operacional explícito. `BinaryHistoryComparator` usa um inteiro sem truncamento.

## 6. Teorema 5 — Separação estrita de atingibilidade e fórmula binária

Na família binária simétrica, p>1/2 é a probabilidade do sinal correto. O prior é uniforme e a perda é 0/1. A escolha por maioria minimiza a perda esperada em cada instante porque as ações não influenciam a informação futura. O erro Bayes e_t é P(Bin(t,p)<t/2)+P(Bin(t,p)=t/2)/2. Por Bhattacharyya,

    e_t <= (1/2)(2 sqrt(p(1-p)))^t <= (1/2) rho^t,
    rho = 1-(2p-1)^2/2.

O número total esperado de erros é no máximo 1/(2(1-rho)); Borel-Cantelli garante finitíssimos erros quase certamente. Em qualquer controlador estocástico finito homogêneo, com distribuição inicial da memória independente do tipo, os suportes das cadeias de memória são iguais para os dois tipos, pois ambas as observações têm probabilidade positiva. Há uma classe recorrente comum alcançável com probabilidade positiva nos dois tipos. Cada nó nela tem massa estacionária positiva nos dois; suas probabilidades de erro para os dois tipos somam um. Portanto o custo médio esperado é estritamente positivo. Isso não implica uma cota positiva uniforme quando o tamanho da memória cresce.

Uma cota explícita para todos os controladores com até m nós, inicialização fixa, e probabilidades múltiplas de 1/d é

    J_avg >= eps^{2(m-1)}/(2m), eps=(1-p)/d^2.

De fato, uma transição de memória positiva tem probabilidade >=eps (produto das probabilidades de ação, observação e atualização); um caminho simples ao nó de uma classe recorrente usa no máximo m-1 transições. Dentro da classe, um nó de massa >=1/m alcança qualquer outro nó em até m-1 passos, fornecendo a mesma cota estacionária multiplicativa. Somando as contribuições dos dois tipos com prior 1/2 resulta a desigualdade. É uma cota conservadora, não a determinação exata do melhor controlador com m nós.

Para um controlador concreto de m=2k+1 nós, use uma contagem saturada em [-k,k], ação pelo sinal e empate uniforme. Sob o tipo 1, a cadeia de memória é passeio aleatório refletido, com probabilidades estacionárias proporcionais a r^j (j=0,...,2k), r=p/(1-p). Isso decorre do balanço detalhado entre vizinhos. Seu erro médio é

    (sum_{j<k} r^j + r^k/2) / sum_{j=0}^{2k} r^j.

A simetria fornece o mesmo custo sob o outro tipo. Esse valor positivo converge a zero. É um testemunho superior, não uma alegação de optimalidade entre todos os controladores finitos.

Para o oráculo irrestrito descontado, e_0=1/2, e_{2k}=e_{2k-1} (k>=1) e e_{2k}-e_{2k+1}=(p-1/2) binom(2k,k)[p(1-p)]^k. A identidade segue condicionando o empate após 2k sinais; fora do empate, o próximo sinal não muda a decisão ótima. A igualdade e_{2k}=e_{2k-1} segue do mesmo argumento com desempate uniforme no instante par e cancelamento simétrico dos dois resultados limítrofes. Usando a série geradora dos coeficientes binomiais centrais,

    (1-beta) sum_{t>=0} beta^t e_t
      = 1/2 - (p-1/2) beta / sqrt(1-4 p(1-p) beta^2).

O programa usa raízes quadradas racionais intervalares por isqrt, combinadas com uma soma de prefixo e a cauda geométrica de Bhattacharyya. A expressão é exata matematicamente; valores irracionais são certificados por intervalos.

## 7. Teorema 6 — Regret probabilístico em relação a um comparador ilimitado aleatório

Na classe passiva do teorema 4, o ganho do oráculo é determinístico dado o tipo y, a saber b_y=c_{a_E}(y), ainda que seu processo de decisões não possua memória finita. Fixe um controlador finito; condicionado ao tipo x, sua lei de ganho é L_x, obtida pelas classes recorrentes. Sob um acoplamento inicial f_xy e transições bilaterais que preservam cada marginal condicionada ao passado conjunto, a lei condicional do ganho do controlador dado (x,y) continua L_x. O limite do oráculo dado y é b_y quase certamente; isso permanece verdadeiro para qualquer acoplamento admissível porque suas marginais não mudam. Logo

    E phi(G_R) = sum_{x,y} f_xy E_{z~L_x}[phi(z-b_y)].

O transporte inicial livre é, portanto, um programa linear racional exato para esperança, excedência e excesso esperado. O caso compartilhado fixa x=y; no caso independente o plano inicial é produto. O contrato terminal transporta os ganhos finais marginais sem impor causalidade e pode ser mais permissivo. Para quantis, basta examinar o suporte finito das diferenças e inverter os extremos de excedência estrita. Para CVaR, o mínimo é a menor combinação limiar/excesso sobre esse suporte. Para o máximo, a representação variacional é convexa no limiar e linear na distribuição do ganho; a troca min-max é válida por compacidade e convexidade. As distribuições testemunhas formam um subconjunto de leis alcançáveis, cuja envoltória convexa dá uma cota inferior via `common_risk`; a maximização de excesso em um limiar dá cota superior. O número de cortes é limitado; eventual intervalo é preservado. Transporte de tipo inicial não equivale a um mecanismo estrutural multi-mundo arbitrário. `shared` refere-se ao estado aumentado completo quando uma regra é fornecida.

## 8. Teorema 7 — Síntese minimax relativa ao oráculo irrestrito

Para cada cenário i, seja [d_i,e_i] o intervalo certificado do melhor comparador irrestrito. A inclusão do menu do aprendiz na classe do comparador permite reduzir e_i pelo melhor valor esperado do menu. Para o controlador j de valor esperado v_ij, a diferença pertence a [v_ij-e_i,v_ij-d_i]. No problema probabilístico com ganho limite G_ij,

    P(G_ij-e_i>u) <= P(G_ij-C_i>u) <= P(G_ij-d_i>u).

Sejam L,U as matrizes desses limites. Para um prior adversarial lambda e uma loteria privada inicial w sobre o menu, a dualidade fraca certifica

    min_j sum_i lambda_i L_ij <= V <= max_i sum_j w_j U_ij.

As propostas de LP são numéricas; a verificação é racional e reconstrói as matrizes. No perfil cardinal enumeram-se todas as subfamílias (até cinco cenários), tomando máximos por ordem. O comparador não muda de classe entre subproblemas. Para quantis, os suportes das matrizes inferiores e superiores são finitos: um limite inferior estritamente acima da tolerância em u invalida u e todo limiar menor; até o próximo ponto do suporte de ambas as matrizes a cota inferior permanece constante. Uma cota superior abaixo ou igual à tolerância certifica o limiar. Não se assume continuidade da função de cauda. Em particular, a obstrução de ordem um pode ser positiva se o aprendiz estiver restrito a um menu e o comparador não.

## 9. Contraexemplo — ausência de limite realizado

Em um ambiente de um estado e duas ações de perdas 0 e 1, escolha blocos alternados. Se o comprimento acumulado antes do bloco j é T, use comprimento max(1,jT) e perda j mod 2. Ao fim de cada bloco, a contribuição anterior tem peso no máximo 1/(j+1). Assim o limite inferior da média realizada é zero e o superior é um. Essa política de histórico/relógio ilimitado não possui ganho limite, apesar do ambiente ser estacionário. Logo não se pode transferir a redução às classes recorrentes de controladores finitos para políticas de memória arbitrária. O objetivo médio geral foi definido com limsup da esperança, e não com um limite aleatório supostamente existente.

## 10. Implementação e reprodutibilidade

- `mobs/unlimited_comparator.py`: interfaces, política de histórico ilimitado e propostas de minimax.
- `mobs/unlimited_comparator_contract.py`: redução causal, oráculos racionais, teoremas especiais, transporte, perfis, quantis e verificador sem NumPy/SciPy.
- `mobs/unlimited_comparator_benchmark.py`: 35 controles sintéticos, incluindo classes indistinguíveis, lock-in, oráculos aleatórios, caudas, CVaR e não convergência.
- `tests/test_unlimited_comparator.py`: 59 testes específicos, enumeração binomial independente, comparação com módulos anteriores, recursões descontadas e adulterações.
- `examples/unlimited_comparator.json`: exemplos CLI.

    python -m mobs run examples/unlimited_comparator.json --out resultado.json
    python -S -m mobs.verify resultado.json
    python -S -m mobs.verify reference.json

Limites: estado aumentado até 12 (2048 entradas do kernel); menu do aprendiz até 64, 512 comparações, caudas fornecidas até 16, controladores com até quatro nós e 48 estados de cadeia aumentada; prefixo até 12 sujeito a 2 milhões de unidades do limite de Bellman; no máximo 4096 seletores para a relaxação exata plenamente observável; perfis até cinco cenários; quantis até 256 pontos; CVaR até 64 cortes. A fórmula binária admite até 257 estados no testemunho analítico saturado, sem enumerar controladores, e até 1024 termos de prefixo. Os programas de política streaming não têm limite de horizonte, mas memória/tempo reais permanecem finitos em qualquer máquina.

A síntese geral de políticas de histórico ilimitado para custo médio/cauda não é resolvida; a classe de adversários também permanece um catálogo de regras de memória finita conhecidas pelo comparador. Para risco aleatório geral fora da classe passiva, não se afirma existência de uma lei de ganho limite nem optimalidade. A implementação não resolve decidibilidade ou optimalidade exata irrestrita de POMDPs gerais. A contagem de registros exatos inclui identidades, extremos alcançáveis e testemunhos analíticos; não equivale a experimentos independentes. Verificação racional por recomputação não equivale a formalização em assistente de provas.

## Referências de fundamentação (sem reivindicação de prioridade)

- Smallwood, R. D.; Sondik, E. J. The optimal control of partially observable Markov processes over a finite horizon. Operations Research 21(5), 1071–1088, 1973.
- Puterman, M. L. Markov Decision Processes: Discrete Stochastic Dynamic Programming. Wiley, 1994.
- Chatterjee, K.; Chmelík, M. POMDPs under Probabilistic Semantics. UAI 2013 / Artificial Intelligence 221, 46–72, 2015. https://proceedings.mlr.press/r11/chatterjee13a.html
- Madani, O.; Hanks, S.; Condon, A. On the undecidability of probabilistic planning and related stochastic optimization problems. Artificial Intelligence 147, 5–34, 2003.
- Rockafellar, R. T.; Uryasev, S. Optimization of conditional value-at-risk. Journal of Risk 2(3), 21–41, 2000.

Os resultados integram ferramentas clássicas à arquitetura MOBS. Não foi realizada revisão bibliográfica exaustiva de originalidade nem revisão científica externa.
