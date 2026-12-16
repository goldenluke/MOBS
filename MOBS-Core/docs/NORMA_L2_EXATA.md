# Norma euclidiana L2: otimização contínua, certificados cônicos e perfis algébricos

MOBS Core 1.6.15. Escopo: modelos abstratos de horizonte finito, perda euclidiana não quadrática, aquisição adaptativa e incerteza condicional. Este documento distingue resultados matemáticos, algoritmos implementados e limitações. Não reivindica prioridade bibliográfica.

## 1. Modelo

Sejam X um conjunto finito de estados, I uma família de distribuições iniciais, U uma classe de kernels condicionais e A = ∏[l_j,h_j] uma caixa compacta racional. A ação terminal a pertence a A. O alvo g_x é racional, de dimensão r, e s_x > 0 é uma escala racional.

$$\ell_x(a)=\frac{\sqrt{\sum_{j=1}^r(a_j-g_{xj})^2}}{s_x}.$$

A política comum π tem recordação perfeita e pode aleatorizar a aquisição. Denotando por τ seu instante de parada, definimos

$$V(J)=\inf_{\pi}\max_{i\in J}\sup_{M\in U}\mathbb E_i^{\pi,M}\left[\ell_{X_\tau}(a_\tau)+\gamma\sum_{t<\tau}c_t\right].$$

O orçamento rígido limita o custo de todo caminho estrutural admissível. A restrição de custo esperado, quando declarada, é sup_M E_i C ≤ B_i para cada i∈J. O perfil é A_k = max_{0<|J|≤k} V(J). Os kernels compartilham a estrutura observacional e os custos; a natureza não antecipa os sorteios privados futuros da política. No regime retangular, as escolhas de linha podem depender do estado, histórico e ação de aquisição. A ação terminal não causa transição. A caixa padrão é o retângulo envolvente dos alvos (coordenadas constantes são ampliadas por uma unidade em ambos os sentidos). Projeção coordenada nesse retângulo não aumenta nenhuma distância euclidiana; portanto, a caixa padrão não perde optimalidade. Caixas fornecidas pelo usuário representam restrições adicionais.

A norma não é diferenciável em a=g_x e não é separável por coordenadas. Não se utiliza a fórmula de curvatura global da extensão suave. Por exemplo, com alvos 0 e 1 e probabilidades 3/4 e 1/4, o mínimo de E|a-X| é 1/4 em a=0, enquanto o mínimo quadrático é 3/16 em a=1/4. Elevar ao quadrado a perda antes da esperança muda o problema.

## 2. Representação cônica exata

Para uma política em forma de sequência, denote por z_h a massa de realização da decisão de parada no histórico h, e por y_h=z_h a_h a ação não normalizada. A forma perspectiva é

$$s_x t_{hx}\ge \|y_h-z_h g_x\|_2,\qquad l_j z_h\le y_{hj}\le h_j z_h.$$

A massa de realização é não negativa, com as igualdades de fluxo usuais de recordação perfeita. Quando z_h=0, a caixa força y_h=0. Para qualquer modelo fixo, a contribuição de um histórico/estado à perda esperada é o coeficiente de alcance induzido pelo kernel e distribuição inicial, multiplicado por t_{hx}. Os coeficientes são não negativos. Custos são funções lineares da realização de aquisição. Um epígrafo comum limita o risco para todos os pares cenário–modelo de um catálogo finito. A formulação é um SOCP; para uma classe contínua, há uma família possivelmente infinita de restrições lineares de risco e custo sobre as mesmas variáveis cônicas. Não se afirma que o código resolva diretamente um SOCP de grande porte: o mestre implementado é um LP sobre uma malha com refinamento, complementado por certificados duais cônicos contínuos. Uma proposta numérica pode falhar sem invalidar uma cota verificada.

## 3. Envoltórios racionais da raiz

Para x≥0 racional e precisão decimal d, se numerador e denominador de x são quadrados inteiros, a raiz é obtida exatamente. Caso contrário, defina D=10^d e k=floor(sqrt(floor(D²x))). Então

$$k/D\le\sqrt{x}\le(k+1)/D.$$

A largura é no máximo 10^{-d}. `sqrt_bounds` usa `isqrt` e `Fraction`, sem conversão para ponto flutuante. A tabela de perdas da malha contém somente limites superiores racionais, divididos pela escala. O erro por ação é no máximo 10^{-d}/s_x.

## 4. Discretização com garantia de primeira ordem

Se h_j é o espaçamento da grade na coordenada j, arredonde aleatoriamente cada coordenada a seus dois vizinhos, mantendo a média. Então Eδ_j=0 e Eδ_j²≤h_j²/4. Pela desigualdade triangular e Jensen,

$$\mathbb E\|a+\delta-g_x\|_2\le\|a-g_x\|_2+\sqrt{\sum_jh_j^2/4}.$$

Somando o erro racional da tabela, defina

$$\Delta=\frac{\operatorname{upper}_d(\sqrt{\sum_jh_j^2/4})+10^{-d}}{\min_x s_x}.$$

A política arredondada tem exatamente a mesma distribuição de aquisição e parada, inclusive custo, para todo kernel. Logo V ≤ V_grid^upper ≤ V+Δ; a mesma desigualdade é válida para um mestre finito admissível. Um certificado inferior D_grid do mestre produz max(0,D_grid−Δ)≤V. A taxa uniforme é O(max h_j), não quadrática; a quina da norma impede uma garantia de curvatura uniforme de segunda ordem. Se o orçamento é inviável na grade, também é inviável no contínuo, pois o decodificador terminal não altera a viabilidade de aquisição. Novas ações racionais podem ser acrescentadas mantendo a grade original e a garantia de erro.

## 5. Dual cônico contínuo

Para massas de Bayes não negativas w_x (agregando as massas dos rótulos de modelos), a perda terminal é F(a)=∑_x (w_x/s_x)||a−g_x||. Para quaisquer vetores u_x com ||u_x||≤1,

$$F(a)\ge b+v^\top a,\quad b=-\sum_x(w_x/s_x)u_x^\top g_x,\quad v=\sum_x(w_x/s_x)u_x.$$

Portanto

$$\inf_{a\in A}F(a)\ge\max\{0,b+\sum_j\min(v_j l_j,v_j h_j)\}.$$

O dual máximo sobre as bolas unitárias é exato por minimax de uma função bilinear sobre compactos convexos. A implementação não requer encontrar esse máximo exatamente: usa candidatos de direções radiais em um ponto âncora, compensação dos subgradientes quando a âncora coincide com um alvo, e uma proposta numérica SLSQP do problema dual cônico (variáveis u_x e epígrafos lineares para os mínimos). Os candidatos são racionalizados e, se necessário, contraídos para dentro da bola usando uma raiz superior. O verificador exige u_x^T u_x≤1 em cada linha. Não utiliza a flag de sucesso do otimizador. O ponto âncora só serve para enriquecer a malha; a prova inferior é independente de ser um minimizador.

Para um prior λ sobre pares cenário–kernel e multiplicadores μ≥0 dos custos, reconstituímos o mestre finito, as massas condicionais não normalizadas de risco/custo e a recursão de Bellman. Substituímos cada ação de parada discreta pela cota cônica anterior e conservamos as alternativas de aquisição. A operação min e a soma com massas não negativas preservam a ordem. O resultado G menos ∑ μ_i B_i é um limite inferior do problema original. Priors e multiplicadores são verificados pelo verificador do mestre herdado, que também confirma a admissibilidade de seus modelos testemunhas. A cota inferior final é o máximo de zero, da cota de discretização e da cota cônica contínua. Uma política robustamente factível fornece o limite superior U. Cada refinamento retém o maior D e o menor U. D=U certifica o valor racional global; D<U permanece intervalar, mesmo que numericamente pequeno.

## 6. Média condicional do decoder

Se uma política discreta para no histórico h com probabilidade m_h e escolhe a_j com probabilidades p_j condicionais à parada, substituímos o decoder aleatório por \bar a_h=∑ p_j a_j. A convexidade da norma implica perda menor ou igual para cada estado; custo e probabilidade de parada não mudam. A média racional é admissível na caixa. A política de média é avaliada novamente com raízes superiores e o oráculo robusto correspondente, incluindo certificados de transporte/KL quando necessários. Não se utiliza uma avaliação nominal como cota robusta.

## 7. Certificado algébrico exato para bola envolvente

Quando a árvore podada contém apenas a parada e cada cenário é uma distribuição inicial pura, não há custo ou transição. Por Jensen, uma única ação determinística é suficiente. Como as perdas são não negativas, elevar o máximo de distâncias ao quadrado preserva o problema nesse caso especial:

$$V^2=\min_{a\in A}\max_{i\in J} \frac{\|a-g_i\|_2^2}{s_i^2}.$$

Um certificado contém centro racional c, raio quadrado racional R≥0, pesos λ_i≥0 somando 1, e satisfaz:

* ||c−g_i||²/s_i²≤R para todo cenário;
* λ_i>0 implica ||c−g_i||²/s_i²=R;
* ⟨∑_i λ_i(c−g_i)/s_i², a−c⟩≥0 para todo a∈A, verificado coordenada por coordenada nos extremos da caixa.

A combinação convexa das perdas quadráticas tem mínimo global em c pela última condição, e vale R pelas duas primeiras. Para toda ação o máximo é pelo menos essa combinação, logo V²=R exatamente. O valor da norma é o número algébrico não negativo √R. Quando R é quadrado racional, os limites racionais coincidem; caso contrário, a saída contém um intervalo racional e `exact_squared_value=R`, `algebraic_exact=true`. O campo `exact` da infraestrutura antiga continua contando somente igualdades racionais D=U. `algebraic_certificates` conta os certificados de raio quadrado, inclusive aqueles já racionais, portanto as contagens não devem ser somadas.

Para dois alvos com o segmento no domínio, o centro é c=(s_jg_i+s_ig_j)/(s_i+s_j) e V=||g_i−g_j||/(s_i+s_j). Os pesos certificados são (s_i,s_j)/(s_i+s_j). Para escalas iguais e caixa padrão, o menor centro envolvente está no fecho convexo dos alvos ativos. Por Carathéodory basta um conjunto afim-independente de até r+1 alvos. Para o suporte T, a equidistância produz o sistema linear racional 2G b = diag(G), onde G é a Gram das diferenças em relação ao primeiro alvo. Enumerar suportes e verificar o raio e os pesos produz um certificado quando encontrado. O algoritmo também tenta centros de um alvo projetado e suportes de dois alvos de escalas diferentes. Caixas arbitrárias e escalas heterogêneas gerais podem exigir centros não capturados por essa enumeração; nesses casos o solucionador geral produz intervalos. Não se estende o argumento de quadratura a cenários mistos ou processos estocásticos.

Se todos os subproblemas de um perfil têm certificado algébrico, o perfil dos raios quadrados e a ordem crítica são calculados exatamente por comparação de racionais. Não é necessário comparar aproximações decimais de radicais.

## 8. Leis cardinais gerais e uma lei métrica independente da dimensão

Sob horizonte finito, classe comum de políticas, perdas não negativas e ausência de orçamento esperado dependente do cenário, a lei de 1.6.13 permanece válida para a norma L2. Em um mestre finito sobre pares cenário–kernel, para cada plano determinístico de aquisição e cada parada, minimize a perda de Bayes no domínio. Escolha subgradientes de cada parcela e um vetor normal ao domínio que satisfaçam a condição de optimalidade. O cone de dependências não negativas balanceadas admite decomposição em raios de suporte de até r+1 (dependência linear mínima no espaço de dimensão r; o vetor normal pode ser tratado como elemento auxiliar). Em cada parcela, a condição balanceada mantém a optimalidade no domínio; sua massa de perda é não negativa. A agregação sobre as paradas e a projeção sobre cenários preservam o limite r+1. Acople as decomposições dos q planos normalizando suas massas e escolhendo massa comum igual ao menor valor de Bayes entre planos. Cada união tem suporte no máximo d=q(r+1). A média sobre subconjuntos de tamanho k de uma família de tamanho ℓ dá

$$A_k\ge\frac{\binom{k-1}{d-1}}{\binom{\ell-1}{d-1}} A_\ell,\quad d\le k\le\ell.$$

A lei separada por planos usa partições k_e≥r+1 e ∑ k_e≤k, como em 1.6.13. A extensão a classes contínuas usa mestres finitos e compacidade da classe convexificada de políticas de horizonte finito. Com orçamento esperado, usa-se a correção bG−B_μ somente com certificado dual admissível, e não a lei irrestrita.

### Lei métrica de ordem 2q (com fator 1/2)

Hipótese adicional: todos os alvos pertencem à caixa de ações. Para um plano e parada, indexe parcelas por α=(i,M,x), com pesos não negativos w_α que já incorporam a escala s_x. Escreva W=∑w_α. Quando W>0, introduza hiperarestas (pares, inclusive de mesmo cenário original)

$$c_{\alpha\beta}=\frac{w_\alpha w_\beta}{W}\|g_\alpha-g_\beta\|_2,\quad\alpha<\beta.$$

Para uma restrição S de cenários, usando a desigualdade triangular para qualquer a∈A,

$$\sum_{\alpha<\beta\text{ em }S}c_{\alpha\beta}\le \frac{W_S}{W}\sum_{\alpha\text{ em }S}w_\alpha\|a-g_\alpha\|\le F_S(a).$$

Logo a massa dos pares contidos em S é limitada pela perda de Bayes restrita. Por outro lado, a média de F(a) escolhendo a como alvo aleatório com pesos w_α/W vale duas vezes a soma de todos os pares. Como os alvos são admissíveis, o mínimo F é no máximo essa média. A decomposição por pares possui, assim, pelo menos metade da massa de Bayes. Custos de aquisição não negativos acrescentam massas de singleton. Para os q planos, normalize as decomposições, acople-as e use massa comum D/2, onde D é o valor de Bayes adversarial mínimo entre planos. As uniões têm suporte de até 2q, e a restrição de qualquer união continua dominada pelo valor de Bayes do respectivo subconjunto. A média combinatória e a aproximação por mestres finitos dão

$$\boxed{A_k\ge\tfrac12\frac{\binom{k-1}{2q-1}}{\binom{\ell-1}{2q-1}} A_\ell},\qquad 2q\le k\le\ell.$$

Isso é uma garantia independente da dimensão do decoder, não uma reivindicação de coeficiente ótimo. Em particular A_ℓ>0 implica A_{2q}>0, quando 2q≤ℓ. Para q=1, a lei dá positividade a partir de pares, embora a saturação do valor possa exigir r+1 cenários. `metric_pair_support_limit` declara 2q quando a caixa contém os alvos; `metric_pair_lower` só é aplicado na ausência de orçamento esperado. O verificador calcula ambas as leis e usa a maior cota válida. A lei métrica não requer suavidade nem poliedralidade e vale para outras métricas quando o decoder admite os alvos e a política pode ser convexificada de forma apropriada. Não se afirma optimalidade de seus coeficientes.

## 9. API, limites e reprodução

```python
from mobs.l2 import l2_robust
from mobs.verify import verify_job
job = l2_robust([{'stop': True}], [[0, 0], [1, 1]])
r = verify_job(job)
assert str(r['exact_squared_value']) == '1/2'
assert r['algebraic_exact']
```

`l2_robust(trees,g,s=None,box=None,resolution=2,digits=12,initial=None,path_budget=None,expected_budget=None,gamma=0,ambiguity='fixed',radius=None,metrics=None,splits=32,oracle_tol='1/1000000',rounds=8,profile=True,threshold=0,tol='1/1000000',refinement_rounds=3)`.

Modos: `fixed`, `rectangular`, `tv`, `segment`, `wasserstein`, `kl_forward`, `kl_reverse`. As semânticas são as dos módulos robustos de origem. `profile=False` calcula o problema global e cotas inferiores cardinais. As ações têm 1 a 4 coordenadas, a grade contém até 1024 pontos, enriquecimento até 128 pontos adicionais dentro do mesmo limite, até oito passagens, precisão de raízes de 4 a 24 casas e até oito cenários para perfil integral. Limites herdados de árvore, mestre, divergência e quantidade de modelos permanecem. Todos os custos e parâmetros do modelo devem ser racionais serializáveis. O processo não usa dados externos.

`python -m mobs run examples/l2.json --out l2_result.json` gera um exemplo; `python -S -m mobs.verify l2_result.json` verifica sem NumPy ou SciPy. A execução da referência inteira inclui os módulos anteriores. O verificador compartilha contratos racionais, mas não chama o solucionador numérico. Certificados algébricos gerais de soma de radicais, otimização SOCP nativa de todos os mestres, horizonte infinito L2 robusto e perdas não convexas não estão implementados. Não há formalização Lean nem revisão externa. Os controles sintéticos verificam consistência e não constituem validação empírica externa.
