# Comparadores aleatórios em horizonte ilimitado

MOBS Core 1.6.36 — especificação matemática e computacional. Núcleo abstrato, sem dependência de domínio. A extensão é uma integração de ferramentas conhecidas de cadeias de Markov, transporte adaptado, medidas de risco e otimização minimax; não se afirma prioridade científica.

## 1. Contrato e interpretação

Uma cadeia de recompensa é `(initial, transitions, losses)` com distribuição inicial μ, matriz estocástica P finita e perdas determinísticas por estado r∈[0,1]. Em cada etapa, cobra-se r(X_t) **antes** da transição. O comparador é outra cadeia (ν,Q,s), não necessariamente ótima. R_T=Σ_{t<T}[r(X_t)−s(Y_t)]. A avaliação aceita estados físicos completos; isso não fornece observações adicionais aos controladores que geraram as cadeias. O helper `controller_reward_chain(model,controller)` incorpora a ação sorteada no estado (x,j,a), preservando as perdas realizadas, inclusive para um controlador estocástico. `mixture_chain(chains,weights)` representa uma loteria finita arbitrária inicial de cadeias por blocos diagonais, com seleção persistente do bloco. A correlação da seleção com o outro mundo depende do contrato inicial. Não confundir mistura inicial com sorteio renovado.

As classes de acoplamento são: (i) transporte terminal dos ganhos médios, irrestrito e usado como envelope externo; (ii) causal bilateral nos históricos completos das cadeias: a cada etapa, a distribuição condicional conjunta pertence a Γ(P_x,Q_y); (iii) independente por etapa; (iv) inversão de CDF com uniforme comum por etapa, dependente da ordenação dos estados. O acoplamento inicial pode ser `free` (otimizado no causal, produto ou inversão de CDF nas modalidades fixas), `shared` (diagonal, exige a mesma distribuição e indexação), `independent` (produto) ou matriz conjunta explícita com marginais corretas. Portanto `independent` nas transições com início compartilhado não significa independência incondicional das trajetórias.

As marginais são fixas sob qualquer acoplamento causal, inclusive dependente de toda a história. Não se impõe uma função estrutural comum a todos os pares de mundos. Tampouco se pretende resolver todos os processos não Markovianos, não estacionários ou adversários endógenos em horizonte infinito. Os acoplamentos dos estados de cadeias induzidas e dos históricos completos de ações podem representar classes diferentes.

## 2. Teorema da redução recorrente

Para uma cadeia finita, as classes fechadas recorrentes C são alcançadas quase certamente; condicionalmente a alcançar C, o teorema ergódico fornece T⁻¹Σ r(X_t)→g_C, onde g_C=π_C·r_C e π_C é a distribuição estacionária da classe, mesmo se periódica. A lei marginal do limite é Σ_C Pr(atingir C) δ_{g_C}. O algoritmo calcula π_C e probabilidades de alcance por sistemas lineares racionais. Logo, simultaneamente nos dois mundos, R_T/T→D=g_{C_X}−g_{C_Y} quase certamente. Isso independe de como os mundos são acoplados, embora a lei de D possa depender do acoplamento. A esperança E D=μg−νk é invariável. A lei de D tem suporte finito contido nas diferenças dos ganhos de classes. Não se afirma convergência de probabilidades de excedência em um átomo do limite; o objeto `limit` é a distribuição do limite, não o limite da distribuição dos indicadores no limiar.

## 3. Teorema de Bellman causal e certificação

Sejam E o conjunto de pares de estados que já pertencem a classes recorrentes nas duas marginais e T seu complemento. E é fechado sob qualquer acoplamento. O payoff terminal é φ(g_i−k_j), com φ(z)=z, 1_{z>u} ou (z−u)_+. Para um seletor estacionário de transportes K, v_E é o payoff e v_T=(I−K_TT)⁻¹ K_TE v_E. Essa inversa existe: cada marginal entra em suas classes fechadas quase certamente, inclusive sob acoplamento adaptativo. Mais fortemente, as probabilidades de não entrada em E até t são limitadas pela soma das duas probabilidades marginais de não entrada, que decaem geometricamente em cadeias finitas. Assim todos os seletores são próprios e o tempo de absorção possui esperança limitada uniformemente. Não se presume ergodicidade da cadeia conjunta.

Para maximizar, se v_i≥max_{γ∈Γ(P_x,Q_y)} Σ γ_j v_j para i∈T, o processo parado em E é supermartingal e a convergência limitada fornece v como cota superior para toda regra causal. A política K que gerou v atinge a cota, logo o valor é ótimo; analogamente, a desigualdade inversa certifica o mínimo. A política de melhoria substitui somente linhas com melhora estrita por planos ótimos do transporte racional. Como o MDP absorvente tem tempo de absorção uniformemente limitado, o valor não piora e melhora estritamente em pelo menos um estado quando há alteração. Os caminhos aumentantes produzem planos com massas múltiplas do inverso de um denominador comum fixo das marginais. Assim, há um conjunto finito de planos possíveis por linha (além da linha produto inicial); a melhoria estrita não cicla. O limite de iterações é explícito. Quando interrompido, o mínimo fica entre o extremo terminal inferior e o valor atingido, e o máximo entre o valor atingido e o extremo terminal superior. A verificação usa o algoritmo primal-dual de transporte racional já integrado ao MOBS. O envelope terminal não incorpora restrições iniciais adicionais e pode ser frouxo.

Contraexemplo: duas cadeias começam em estados transientes determinísticos, a primeira sorteia um ganho Bernoulli(1/2) absorvente na primeira transição, a segunda na segunda transição. As leis terminais coincidem; transporte irrestrito admite Pr(D>0)∈[0,1/2], mas na segunda transição a primeira realização já pertence ao passado e a marginal condicional da segunda é Bernoulli(1/2), impondo independência dos sorteios. Logo Pr(D>0)=1/4 para toda regra causal. Com sorteios simultâneos, o máximo volta a 1/2. Com zero iterações, a política independente atinge 1/4 e o envelope é [1/4,1/2].

## 4. Quantis e CVaR assintóticos

Para risco superior de falha α∈[0,1), o quantil robusto é inf{u:sup_γ Pr(D>u)≤α}; a desigualdade estrita é intencional. O verificador examina todas as diferenças de ganhos, com limites inferiores e superiores para a probabilidade de excedência; o maior suporte é sempre viável. Suportes negativos são permitidos. É o quantil do limite aleatório, não o limite de quantis de R_T/T em casos com átomos.

Para massa de cauda a∈(0,1], CVaR_a(D)=min_η[η+E(D−η)_+/a]. Para o mínimo sobre acoplamentos, as duas minimizações comutam; basta examinar o suporte de D e resolver o problema de excesso mínimo em cada ponto. Para o máximo, a distribuição alcançável de D é convexa por aleatorização inicial de regras de transporte, preservando o contrato marginal condicional. A fórmula variacional fornece, para qualquer η, uma cota superior η+sup_γ E(D−η)_+/a. Para uma família finita de leis efetivamente atingidas L_j, o pior CVaR sobre sua envoltória convexa fornece uma cota inferior calculada exatamente por min_η max_j [η+E_{L_j}(D−η)_+/a], usando dualidade minimax e interseções de funções afins por partes. A mistura testemunha é verificada pelo núcleo de CVaR. O algoritmo adiciona leis atingíveis por melhoria causal, usando o limiar ótimo da envoltória, e fecha o intervalo quando as cotas coincidem. Não restringe a busca superior do CVaR ao suporte. O limite de limiares pode deixar um intervalo; não se afirma convergência sob qualquer limite fixo de recursos.

Para duas perdas Bernoulli simétricas absorventes com início livre, o CVaR mínimo é zero e o máximo para a=3/4 é 1/3. No controle de sorteio retardado, a distribuição do regret é (-1,0,1) com massas (1/4,1/2,1/4), dando CVaR_{1/2}=1/2. A referência implementa CVaR estático do ganho aleatório limite, não CVaR condicional aninhado em toda a trajetória infinita.

## 5. Regret descontado aleatório

Para 0<β<1, R_∞=Σ β^t(r_t−s_t), e |R_∞−R_H|≤B_H=β^H/(1−β). Portanto, para o mínimo ou máximo sobre acoplamentos causais, a probabilidade de excedência infinita está entre os extremos correspondentes da probabilidade finita nos limiares u+B_H e u−B_H. O mesmo deslocamento vale para o excesso esperado. Qualquer acoplamento finito pode ser estendido por transições produto; o limite vale para as duas extremizações. A esperança descontada é calculada exatamente por μ(I−βP)⁻¹r−ν(I−βQ)⁻¹s, sem truncamento e independente do acoplamento. O módulo avalia comparadores fixos (inclusive cadeias em blocos), não substitui o oráculo a cada horizonte; trocar o comparador mudaria o problema.

## 6. Teorema de garantia uniforme sem desconto

Se todos os ganhos marginais são constantes g e k respectivamente, existem potenciais de Poisson h e b com r−g=h−Ph e s−k=b−Qb. Então, sob qualquer acoplamento causal,

R_t=t(g−k)+h(X_0)−h(X_t)−b(Y_0)+b(Y_t)+M_t,

onde M_t é martingal em relação ao histórico conjunto. Seja B=osc(h)+osc(b) e W a soma das maiores amplitudes condicionais dos potenciais nos suportes das linhas respectivas. Os incrementos martingais têm amplitude condicional ≤W. A desigualdade maximal de Hoeffding fornece Pr(∃t≤n:M_t≥r)≤exp(−2r²/(nW²)) quando W>0. Alocando α_j=α/[(j+1)(j+2)] às épocas [2^j,2^{j+1}), com soma α, o raio conservador de época é W√(2^j ceil(log₂((j+1)(j+2)/α))), arredondado racionalmente para cima. Para todos os horizontes, no mesmo evento de probabilidade ≥1−α, R_t≤t(g−k)+B+raio. Para W=0, M_t=0. Também vale o teto determinístico t. Se g=k, a cota superior é sublinear de ordem O(√(t log log(et))) para α fixo; se g<k a cota superior também não exige crescimento linear positivo (não se afirma |R_t| sublinear). Os valores consultados não limitam o horizonte da garantia. O certificado exige ganhos constantes em todos os estados de cada cadeia, condição suficiente mais forte que o necessário.

## 7. Cruzamento infinito de fronteiras afins

Seja b_t=b₀+ct. A DP finita carrega a diferença acumulada e encerra a busca ao primeiro cruzamento estrito. Os extremos finitos são cotas inferiores para os extremos infinitos. Como R_t/t→D, {D>c} implica cruzamento eventual e fornece outra cota inferior. Se ganhos marginais são constantes e a=c−(g−k)>0, o evento tardio t≥H+1 exige M_t>a t+b₀−B. A supermartingal exponencial exp(λM_t−λ²W²t/8), com λ=4a/W², e a desigualdade de Ville dão

Pr(cruzamento em algum t≥H+1) ≤ min(1, exp[−4a(b₀−B)/W²−2a²(H+1)/W²]).

A implementação substitui exp(−x) por 2^{-max(0,floor(x))}, com expoente limitado a 1024 para manter saída finita; isto é conservador. W=0 admite verificação determinística. Somando a cota tardia ao extremo finito, obtém-se um limite superior para ambos os extremos infinitos. Quando cada perda é conservada ao longo de todas as transições e b₀≥0, R_t=tD exatamente e o cruzamento infinito equivale a D>c, sem precisar de ganhos constantes. Na igualdade D=c, não se deduz cruzamento por convergência apenas. Para uma fronteira não negativa sublinear e ganhos persistentes, Pr(D>0) é a probabilidade exata de cruzamento. O controle raro com massa 1/10 dá máximo 1/10 e mínimo zero. Para cadeias gerais com múltiplos ganhos ou inclinação não positiva relativamente ao gap, pode restar cota superior trivial 1.

## 8. Síntese minimax e perfil cardinal

O menu completo de controladores em malha racional é o da versão 1.6.34. Para a síntese de ganho médio, a cadeia induzida em (x,j) usa perda condicional média por estado; pela lei forte martingal, a diferença entre perdas realizadas e suas esperanças condicionais tem média temporal tendendo a zero. Assim o ganho marginal é correto; o acoplamento é definido **nessas cadeias induzidas**, não no processo aumentado por ações. Para avaliar a lei de perdas realizadas em horizontes finitos use `controller_reward_chain`.

A regra do comparador pode ser `first_optimal` (primeiro controlador de ganho esperado mínimo, na ordenação canônica), `worst_optimal` (adversário escolhe qualquer ótimo esperado), `random_optimal` (loteria uniforme dos ótimos esperados) ou `specified` (pesos racionais dados por modelo na ordem do menu). A escolha do comparador é fixa antes do sorteio privado inicial do controlador do agente. Para comparadores em loteria, os pesos são independentes da loteria do agente, e cada par admite seu próprio acoplamento. Se `initial='shared'`, o estado físico é comum e ambas as memórias iniciais são zero. Essa ambiguidade é retangular por pares de controladores; não se exige uma única função estrutural global.

Para cada linha (modelo,regra de escolha do comparador), e cada controlador p, L_ip≤G_ip≤U_ip são os extremos superiores de risco certificados. Para pesos w e prior λ, min_p Σ_i λ_i L_ip≤V≤max_i Σ_p w_p U_ip. O LP é somente proponente numérico; a verificação refaz a avaliação racional. O perfil cardinal A_k=max_{|J|≤k}V(J) é calculado enumerando todas as subfamílias, preservando a classe de controladores. A escolha de pesos `specified` não é suportada no perfil; o comparador ótimo por modelo não depende do subconjunto. O controle binário de regime persistente fornece 1/2 com memória unitária e zero com duas memórias (primeiro oráculo ótimo). Três regimes fornecem perfil (0,1/2,2/3). O desempate adversarial do oráculo é mais oneroso e pode ser rejeitado pelo limite de pares; num controle de dois ótimos com mesma média e dispersões diferentes, o pior desempate dá 1/3, contra 1/4 para loteria uniforme.

## 9. Interfaces, limites e reprodução

- `random_comparator_limit`, `random_comparator_quantile`, `random_comparator_cvar`, `random_comparator_discounted`, `random_comparator_uniform`, `random_comparator_crossing`: duas cadeias fornecidas explicitamente.
- `random_comparator_synthesis`, `random_comparator_profile`: catálogo persistente de modelos, menu completo de controladores da malha. Funções `mixture_chain` e `controller_reward_chain` são construtores auxiliares Python.
- Até 16 estados por cadeia, produto de até 64, 128 iterações de melhoria, 64 pontos de suporte de CVaR e até 64 cortes de limiar; prefixos explícitos até 12 etapas e 100.000 chamadas distintas de recursão. Síntese: até 8 modelos, 64 controladores canônicos e 512 pares, limitados também pelo contrato do menu herdado. Perfis até 4 modelos; consultas uniformes até 10^12. Problemas acima desses limites são rejeitados, não declarados ótimos. A extensão não formaliza provas em Lean. As contagens de certificados incluem extremos de transporte, subproblemas aninhados e verificações de desigualdades, não estudos independentes.

```bash
python -m mobs run examples/random_comparator.json --out resultado.json
python -S -m mobs.verify resultado.json
python -S -m mobs.verify reference.json
python -m unittest discover -s tests -p test_random_comparator.py -v
```

## 10. Referências e delimitação de originalidade

- Moulos, V. Bicausal Optimal Transport for Markov Chains via Dynamic Programming. ISIT, 2021. https://arxiv.org/abs/2010.06831
- Rockafellar, R. T.; Uryasev, S. Optimization of Conditional Value-at-Risk. Journal of Risk, 2000.
- Glynn, P. W.; Infanger, A. Solving Poisson's Equation: Existence, Uniqueness, Martingale Structure, and CLT. https://web.stanford.edu/~glynn/papers/2022/GInfanger2022.pdf
- Hoeffding, W. Probability Inequalities for Sums of Bounded Random Variables. JASA, 1963.
- Howard, S. R. et al. Time-uniform Chernoff bounds via nonnegative supermartingales. Probability Surveys, 2020.

Os teoremas desta especificação são formulações e demonstrações dentro dos contratos do MOBS, não reivindicações de descoberta de resultados clássicos. Revisão externa, prioridade bibliográfica, comparadores endógenos gerais com memória ilimitada, mecanismos multi-mundo coerentes e síntese infinita irrestrita permanecem abertos no projeto.
