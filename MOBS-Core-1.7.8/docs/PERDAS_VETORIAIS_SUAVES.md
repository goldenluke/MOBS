# Perdas vetoriais suaves e perfis robustos certificados

MOBS Core 1.6.14 — elaboração matemática e protocolo computacional. Todos os exemplos são abstratos. Esta extensão distingue teoremas gerais para perdas convexas diferenciáveis de uma implementação racional finita de famílias específicas. Não constitui reivindicação de prioridade bibliográfica.

## 1. Modelo e hipóteses

Seja X um conjunto finito de estados ocultos, I uma coleção finita de distribuições iniciais, A = ∏[l_j,h_j] ⊂ R^r a caixa de ações de recuperação, e U uma classe comum de kernels condicionais. As árvores de aquisição têm horizonte finito, estrutura observacional e custos comuns, incluindo a possibilidade de parada. As políticas têm recordação perfeita; a aquisição pode ser aleatorizada, e a decisão terminal pode depender de todo o histórico observável. A classe retangular permite escolhas adversariais independentes em cada linha, histórico e ação, após observar a ação de aquisição e o estado. A classe persistente conserva um modelo por trajetória. Uma decisão de parada não induz nova transição. A perda terminal f_x(a) é não negativa, convexa e C¹ em uma vizinhança da caixa (ou possui extensão C¹ até a fronteira). As escalas positivas são incorporadas em f_x. Custos de aquisição são não negativos, e a perda de aquisição é γ vezes o custo. O orçamento de caminho é estrutural, incluindo ramos de probabilidade zero.

Para J ⊆ I, definimos

$$V(J)=\inf_{\pi\in\Pi_B(J)}\max_{i\in J}\sup_{M\in U} R_i(\pi,M),\qquad R_i=\mathbb E_i^{\pi,M}[f_{X_\tau}(a_\tau)+\gamma\sum_{t<\tau}c_t].$$

A restrição de custo esperado é `sup_M C_i(π,M) ≤ B_i` para cada i ∈ J, onde C exclui γ e a perda terminal. O conjunto admissível depende de J somente por essas restrições. V(J)=+∞ se não houver política admissível. O perfil é A_k = max_{0<|J|≤k} V(J). A grade de ações não altera estados, kernels, observações ou restrições de aquisição.

## 2. Contrato racional de perda

O código implementa

$$f_x(a)=s_x^{-1}\sum_{t=1}^{m_x}w_{xt}\,\phi_{xt}(u_{xt}^\top(a-g_x)+b_{xt}),\quad w_{xt}\ge0,\quad s_x>0,$$

com a seguinte exceção notacional para Bregman: o argumento é z=uᵀa+b e a referência é z₀=uᵀg_x+b. Os termos disponíveis são:

* `power`: φ(z)=z^p, p ∈ {2,4,6,8};
* `positive_power`: φ(z)=(max(0,z))^p, p inteiro entre 2 e 8;
* `huber`: φ(z)=z²/2 se |z|≤δ, e δ|z|−δ²/2 caso contrário; δ>0;
* `bregman_power`: φ(z;z₀)=z^p−z₀^p−p z₀^{p−1}(z−z₀), p ∈ {2,4,6,8}.

Todos são convexos e não negativos, inclusive Bregman por convexidade do gerador. Huber e potência positiva de grau 2 são C¹ com gradiente Lipschitz, mas não necessariamente C². Potências pares e Bregman polinomial são C∞. Pesos e direções específicos por estado permitem anisotropia, acoplamento entre coordenadas, heterogeneidade e singularidade. Uma quadrática PSD racional pode ser expressa por soma de quadrados de formas lineares com pesos racionais não negativos (fatoração LDLᵀ racional). A quadrática euclidiana não escalada é a perda padrão. Offset desloca o residual; não se exige que g_x minimize toda perda nem que g_x pertença à caixa. A ação recuperada, porém, deve sempre pertencer à caixa.

## 3. Teorema de discretização de segunda ordem

Suponha que, ao variar somente a coordenada j, a derivada parcial ∂_j f_x tenha constante Lipschitz L_xj uniforme sobre a caixa. Uma Hessiana contínua satisfaz esta hipótese se sup_A |∂²_jj f_x| ≤ L_xj. Seja uma grade retangular de passo h_j=(b_j−a_j)/m_j, com endpoints incluídos. Para cada ação a, sorteie independentemente, em cada coordenada, os endpoints vizinhos com probabilidades que conservam a média. Denote a ação arredondada por Z. Então E[Z]=a e Var(Z_j) ≤ h_j²/4. Mais precisamente, se a_j está entre t e t+h_j, Var(Z_j)=(a_j−t)(t+h_j−a_j).

**Teorema 1.** Para todo estado x,

$$0\le \mathbb E f_x(Z)-f_x(a)\le \Delta_x=\frac18\sum_j L_{xj}h_j^2.$$

Prova. A primeira desigualdade é Jensen. Substitua coordenadas uma por vez, mantendo as demais fixas, inclusive as já sorteadas. Pela desigualdade de suavidade unidimensional, a diferença esperada em cada etapa é no máximo L_xj Var(Z_j)/2, pois o termo linear tem média zero condicionalmente às demais coordenadas. A soma telescópica fornece a cota. Não é preciso controlar as derivadas cruzadas para este arredondamento independente. □

Para `power`, L_xj é majorado pela soma, dividida por s_x, de w p(p−1) max(|z_min|,|z_max|)^{p−2}u_j². Os extremos afins são computados exatamente na caixa. Para `positive_power`, use max(0,z_max); para Huber use 1; para Bregman use os extremos de z=uᵀa+b, porque a parte subtraída é afim. O código reconstrói cada uma dessas cotas em frações racionais.

**Corolário 1.** Se V_G é o ótimo restrito aos decodificadores da grade, com aleatorização permitida, então, para Δ=max_x Δ_x,

$$V\le V_G\le V+\Delta.$$

Prova. Toda política de grade é contínua admissível. Para a outra direção, arredonde somente a ação terminal de uma política contínua; preservam-se as probabilidades de aquisição, parada, histórico, estado e custos, para cada kernel e cenário. A perda aumenta no máximo Δ. A mesma transformação preserva todas as restrições de custo esperado e de caminho. Tome o ínfimo, mesmo se não for atingido. Portanto a viabilidade das duas classes é equivalente. A desigualdade aplica-se a qualquer classe de kernels admitida no modelo, inclusive infinita, sem tomar média sobre o kernel adversarial. □

Se o solucionador de grade fornece D_G≤V_G≤U_G, então max(0,D_G−Δ)≤V≤U_G. A prova é também válida para uma grade enriquecida com outros pontos da caixa. Uma certificação de inviabilidade da grade transfere-se exatamente para o problema contínuo; um resultado numérico inconclusivo não transfere inviabilidade.

Com passos proporcionais a h, o erro O(h²) implica O(ε^{−r/2}) pontos para erro de discretização ε, em dimensão r fixa e constantes de curvatura fixas. Isso é contagem de pontos, não garantia de complexidade global de otimização. Em particular, existe maldição da dimensionalidade, e a separação adversarial também tem custo.

## 4. Recuperação contínua por média condicional

**Teorema 2.** Em qualquer nó h de parada, seja p_h a massa de parada e a distribuição condicional de decodificadores a_d com pesos z_d/p_h. Substituir todos os decodificadores sorteados por

$$\bar a_h=\sum_d z_da_d/p_h$$

não modifica nenhuma probabilidade de aquisição ou custo e não aumenta a perda para nenhum estado, cenário ou kernel admissível. Prova: a caixa é convexa, e Jensen vale para f_x separadamente. Se p_h=0, a escolha do decodificador é irrelevante. □

O módulo recompõe a política de média, não apenas usa Jensen como afirmação de existência. O risco robusto é reavaliado: exatamente no catálogo fixo, nas classes retangulares por linhas e TV; mediante envelopes polinomiais no segmento persistente; mediante provas de transporte e logaritmos racionais em Wasserstein/KL. Quando a nova avaliação de custo é excessivamente conservadora, a política de grade já certificada permanece disponível. Usa-se o menor limite superior comprovadamente factível.

Exemplo: dois alvos 0 e 1, perda quadrática, sem informação. A grade {0,1} tem ótimo aleatorizado 1/2. O decoder médio 1/2 tem risco 1/4. O certificado contínuo fecha exatamente em 1/4, apesar de a ação ótima não pertencer à grade. A grade não deve ser confundida com uma restrição física de quantização dos decodificadores: o alvo desta extensão é o espaço contínuo.

## 5. Limite inferior por gradientes e dualidade

Um mestre robusto finito contém modelos admissíveis W⊆U. Os pesos λ_iM ≥0, Σλ_iM=1 e μ_iM≥0 são prior adversarial e multiplicadores de orçamento. Não é necessário que sejam duais ótimos. Para todo decisor robustamente factível,

$$V(J)\ge \inf_\pi\{\sum_{i,M}\lambda_{iM}R_i(\pi,M)+\sum_{i,M}\mu_{iM}C_i(\pi,M)\}-\sum_{i,M}\mu_{iM}B_i.$$

No problema sem orçamento explícito o mestre usa um teto redundante de caminho máximo; seus multiplicadores continuam admissíveis. O modelo agregado preserva a identidade persistente do modelo no estado oculto. Em cada histórico h, propagamos separadamente massas w para risco e v para custo pelos kernels conjuntos. A parada exige minimizar F_h(a)=Σ_x w_h(x) f_x(a), somando também as cópias de estados dos diferentes modelos. Para qualquer âncora a∈A,

$$\inf_{b\in A}F_h(b)\ge \max\{0,F_h(a)+\sum_j\min[\partial_j F_h(a)(l_j-a_j),\partial_j F_h(a)(h_j-a_j)]\}.$$

**Teorema 3.** A recursão de Bellman que substitui o mínimo de parada pela expressão acima e mantém exatamente os custos de aquisição, as transições e os mínimos sobre ações fornece uma cota inferior para o ínfimo Lagrangiano de *todas* as políticas contínuas. Prova: desigualdade de suporte convexa em cada parada; por indução retrospectiva, somas ponderadas não negativas e mínimo preservam a ordem. Subtrair o termo orçamentário produz D_tan. □

A igualdade é possível quando cada âncora relevante satisfaz a condição de primeira ordem na caixa. Para quadráticas, o gerador examina conjuntos ativos racionais e resolve sistemas lineares; casos singulares são permitidos. Para os demais termos, L-BFGS-B propõe âncoras, mas seu status e suas tolerâncias não fazem parte da prova. A verificação racional testa a caixa, reconstrói o gradiente e calcula o limite. Se o otimizador falhar, uma âncora da grade ainda é válida. O limite inferior final combina 0, D_G−Δ e D_tan; o superior combina grade e média condicional. A igualdade D=U certifica o ótimo global, inclusive para a classe contínua de decodificadores.

## 6. Enriquecimento adaptativo

Em cada subfamília, o algoritmo começa pela grade regular. Novos pontos racionais são extraídos das âncoras e das médias condicionais. A grade regular permanece incluída; a sequência de menus é aninhada. Cada passagem possui seu próprio mestre, prior, política e certificados adversariais. O relatório final toma o máximo dos limites inferiores válidos e o mínimo dos limites superiores válidos, conservando provas anteriores. Um certificado de inviabilidade é conclusivo. Interrupções por limite de rodadas, memória ou ausência de novos pontos não são provas de optimalidade.

A convergência do erro *de discretização* segue do Teorema 1 quando a grade é refinada. Não foi demonstrada convergência da regra heurística de enriquecimento isolada. Também não se promete convergência do gap numérico para ambiguidade KL, segmento contínuo ou orçamento no limite; o oráculo robusto subjacente pode permanecer intervalar.

## 7. Leis cardinais para perdas suaves gerais

Esta seção independe da forma polinomial dos termos. Seja A um conjunto convexo compacto não vazio em R^r; perdas não negativas convexas C¹, número finito q de planos determinísticos de aquisição e parada (sem fixar o decoder terminal), classe de kernels comum e recordação perfeita. Para cada prior adversarial finito sobre pares cenário–kernel, cada plano e histórico terminal tem uma função de Bayes F(a)=Σ_i λ_i f_i(a), onde f_i incorpora o estado terminal e a mistura de kernels condicionados ao histórico. Agrupar por cenário preserva convexidade e não negatividade. A compacidade fornece um minimizador a*.

**Lema de decomposição suave.** Seja a* minimizador de F em A. Existe n∈N_A(a*) (cone normal externo) com Σ_i λ_i∇f_i(a*)+n=0. Considere o cone de coeficientes não negativos cuja combinação das colunas ∇f_i(a*) e n é zero. O vetor (λ,1) pertence a esse cone (se n=0 também se pode omitir a última coluna). Um cone poliédrico pontado contido no ortante é gerado por raios extremos. Cada raio tem suporte de no máximo r+1: se o núcleo restrito ao suporte tivesse dimensão maior que 1, seria possível perturbar os coeficientes nos dois sentidos, mantendo positividade para perturbações pequenas, contradizendo extremalidade. Para cada raio, a combinação de gradientes é −c n com c≥0, de modo que a* minimiza também a função de Bayes parcial, pela desigualdade de suporte e definição de normal. Cada contribuição w_T=Σ_i c_i f_i(a*) é não negativa, depende de no máximo r+1 cenários e as contribuições somam F(a*). Restringir a qualquer S preserva as contribuições dos T⊆S, pois os coeficientes dos raios não ultrapassam os pesos originais de S. Custos não negativos são adicionados como contribuições singleton. □

Para cada plano e, somando sobre folhas e custos, obtém-se uma decomposição de massa B_e=ínfimo de Bayes daquele plano. Seja D=min_e B_e. Se D=0, a lei não negativa é trivial. Caso contrário, acople as distribuições normalizadas de testemunhas dos q planos (por exemplo, produto), atribua massa total D e projete cada tupla na união de seus suportes. Os pesos W_T não negativos têm |T|≤d=q(r+1), total D e satisfazem, para qualquer subfamília S,

$$\lambda(S)V_U(S)\ge\sum_{T\subseteq S} W_T.$$

De fato, para cada plano, a soma das massas conjuntas contidas em S é no máximo D/B_e vezes a massa original contida em S, e D/B_e≤1. Logo a mesma cota vale para o mínimo entre planos. A média uniforme sobre subconjuntos de tamanho k de uma família de tamanho ℓ fornece Eλ(S)=k/ℓ e Pr(T⊆S)=binom(k,|T|)/binom(ℓ,|T|).

**Teorema 4.** Sem restrições de custo esperado específicas por cenário,

$$\mathfrak A_k(U)\ge\frac{\binom{k-1}{d-1}}{\binom{\ell-1}{d-1}}\mathfrak A_\ell(U),\qquad d\le k\le\ell\le n.$$

Para classe arbitrária de kernels, use mestres finitos que aproximam o valor robusto. Uma justificação: para cada grade finita, o simplex de políticas mistas é compacto; a propriedade de interseção finita dos conjuntos fechados de restrições de risco mostra que o supremo dos valores sobre conjuntos finitos de kernels coincide com o valor robusto de grade. A aproximação uniforme do Teorema 1 permite passar ao contínuo. Para A convexo compacto geral, uma rede finita uniforme e continuidade das perdas dão aproximação de primeira ordem suficiente para o mesmo argumento; a taxa quadrática aqui depende da caixa e da regularidade por coordenada. Dualidade minimax de jogos finitos ou compactos convexificados fornece priors finitos aproximantes. A lei não contém |U|. A ambiguidade retangular é representável por atribuições de linhas em histórias finitas; para políticas com recordação perfeita, o mesmo adversário pode conhecer a ação de aquisição realizada, não a aleatorização futura privada. □

**Separabilidade.** Se a caixa é produto de intervalos e cada perda é soma de termos de uma única coordenada, os mínimos se separam. Aplique o lema em dimensão 1 a cada coordenada; d=2q, independentemente da dimensão nominal. O verificador detecta essa propriedade sintaticamente nas direções. Para perdas acopladas gerais usa d=q(r+1). Mais geralmente, a decomposição em blocos independentes permite substituir r pelo maior tamanho de bloco; a detecção geral de blocos ainda não é implementada.

**Lei separada.** Para alocações k_e≥r+1, Σ_e k_e≤k, a aplicação da lei de um plano seguida da união de testemunhas e normalização dos priors fornece

$$\mathfrak A_k\ge\frac{\mathfrak A_\ell}{\sum_e \binom{\ell-1}{r}/\binom{k_e-1}{r}}.$$

Para justificar: cada plano tem uma subfamília testemunha de valor ≥f_e D, onde f_e é o fator cardinal do plano; escolha o prior de cada testemunha, misture-os com pesos proporcionais a 1/f_e, e use não negatividade para limitar o valor de cada plano por sua própria parcela. O verificador usa alocação balanceada; a convexidade discreta do inverso binomial (ou a escolha direta dessa alocação válida) é suficiente para a cota. A lei separada não é aplicada automaticamente a orçamentos específicos por cenário.

**Orçamento.** Com λ,μ de um mestre admissível, seja G o mínimo Lagrangiano bruto e B_μ=Σ μ_iM B_i. A mesma decomposição, agora incluindo custo ponderado, fornece λ(S)V(S)≥Σ_{T⊆S}W_T−B_μ(S) sob viabilidade. A média combinatória dá A_k≥max(0,b_{k,ℓ,d}G−B_μ), para λ de massa 1. O código usa uma cota inferior certificada de G obtida por tangentes, não o ótimo de grade como se fosse o contínuo. Não se assume dualidade forte para qualquer problema contínuo restrito. A inviabilidade é certificada pelos mestres de custo; a extensão não implementa transferência cardinal adicional de testemunhas puramente orçamentárias além da propagação por inclusão.

## 8. Optimalidade estrutural e perdas estritamente convexas

Em q blocos disjuntos de r+1 cenários, plano e revela todos os cenários exceto seu próprio bloco, que colide em uma observação. Nesse bloco, use as perdas a_j² (j=1,…,r) e (Σ a_j−1)², com A=[0,1]^r. Qualquer família própria omite um cenário de algum bloco; escolha seu plano, resolva as equações restantes exatamente, e decodifique individualmente os demais. Logo A_k=0 para k<q(r+1). Para a família completa, prior uniforme e Cauchy–Schwarz implicam, em cada plano,

$$\sum_{j=1}^r a_j^2+(1-\sum_j a_j)^2\ge\frac1{r+1}.$$

A média uniforme dos planos, com a_j=1/(r+1) em seu bloco, e recuperação perfeita nos demais, atinge o limite. Assim A_n=1/[q(r+1)^2]. A ordem crítica n é exata. A classe de perdas suaves gerais (mesmo polinômios quadráticos) não admite limiar universal menor. Uma ambiguidade persistente genuína que somente acrescente um sinal independente e irrelevante conserva a construção. Para separáveis use r=1 e obtenha ordem 2q. O limiar exato não prova a optimalidade de todos os coeficientes da lei binomial. Os exemplos quadráticos rank-one são convexos, não necessariamente estritamente convexos; acrescentar uma penalização ε||a−g_x||² preserva a separação até uma tolerância O(ε) na caixa, mas não necessariamente o perfil de zeros exatos.

## 9. Exemplos, API e certificação

```python
from mobs.smooth import smooth_robust
from mobs.verify import verify_job
from mobs.dynamic_benchmark import leaf

job = smooth_robust([leaf()], [[0], [1]], box=[[0, 1]], resolution=1)
assert verify_job(job)['bounds'] == [__import__('fractions').Fraction(1, 4)] * 2
```

Campos de entrada: `trees`, `g`, `s`, `box`, `terms`, `resolution` (inteiro ou vetor por coordenada), `refinement_rounds`, `initial`, `path_budget`, `expected_budget`, `gamma`, `ambiguity`, `radius`, `metrics`, `splits`, `oracle_tol`, `rounds`, `profile`, `threshold`, `tol`. As ambiguidades são `fixed`, `rectangular`, `tv`, `segment`, `wasserstein`, `kl_forward` (D(q||p)), `kl_reverse` (D(p||q)). `segment` exige exatamente dois endpoints e parâmetro afim persistente. `metrics` é o mapa de tamanho do alfabeto conjunto para matriz métrica racional. Os parâmetros da ambiguidade são os mesmos dos respectivos módulos anteriores. Todos os números exatos são inteiros ou strings racionais (não floats). A `box` é obrigatória: nenhum teorema de redução de ação não limitada é assumido.

Cada `subproblems[J]` contém uma lista de passagens com pontos adicionais, certificado mestre e política robusta, âncoras por nó, e provas adversariais da política média quando necessárias. `verify_smooth` reconstrói todo o contrato, calcula curvaturas, a grade, as avaliações do mestre, os limites contínuos, as leis cardinais e a agregação por inclusão. Não importa NumPy/SciPy; usa rotinas racionais compartilhadas com outros verificadores. A contagem `certificates` refere-se a subfamílias contínuas certificadas, não ao número de todas as provas internas ou experimentos independentes. `exact` conta somente subfamílias cujo intervalo final fechou. `profile=False` calcula apenas a família global e cotas cardinais transferidas, sem afirmar valores exatos nas ordens menores.

Limites: dimensão até 4, até 32 termos por estado, até 1024 decodificadores por menu, 128 pontos adicionais, 8 passagens, 128 intervalos por coordenada, até oito cenários para perfil integral, demais limites de estados, árvores, mestres e ambiguidades herdados do Core. O espaço de perda é restrito às famílias racionais implementadas. Não há aceitação de callables arbitrários, garantia para perdas não convexas, log-loss geral em simplex, ações ilimitadas, horizonte infinito com perdas suaves, ou formalização em assistente de provas. A verificação é independente do otimizador, não uma auditoria externa. Não se confunde precisão certificada dos controles sintéticos com evidência empírica.
