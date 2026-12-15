# Leis cardinais multiplicativas robustas — 1.6.13

## Contrato

Árvore finita comum, com estrutura observável e custos compartilhados por todos os kernels. Uma política não observa o índice do kernel nem o estado oculto. O adversário escolhe um modelo admissível; no caso retangular, um modelo é uma atribuição de linhas condicionais para todos os históricos, ações e estados. Ele não observa a moeda privada futura da política. A classe de políticas permite misturas privadas e possui recordação perfeita. O orçamento rígido, quando presente, é estrutural e comum. Perdas terminais convexas poliédricas não negativas, com escalas positivas; custos penalizados não negativos. O conjunto finito comum de decodificadores da versão 1.6.6 domina todas as ações contínuas estado a estado, sem depender do kernel. Cenários são distribuições iniciais; a ambiguidade é mantida quando se restringe um cenário. O número q conta planos determinísticos de aquisição e parada, não decodificadores e não modelos adversariais. Não se pressupõe identificabilidade do kernel.

## Teorema 1 (lei binomial robusta)

Sem restrições adicionais de custo esperado, sejam V(J)=inf_pi max_{i em J} sup_{M em U} R_i(pi,M) e A_k=max_{0<|J|<=k} V(J). Para d=q(r+1), d<=k<=ell<=n,

A_k >= binom(k-1,d-1)/binom(ell-1,d-1) A_ell.

Para L1 separável, pode-se usar d=2q. Para k<d, a cota uniforme é zero; em k=ell a identidade vale sempre. A classe U pode ser contínua, sem exigir convexidade ou retangularidade.

### Demonstração

A redução finita dos decodificadores, junto da árvore finita, permite representar as políticas como misturas de um conjunto finito de políticas puras completas. Por recordação perfeita, são equivalentes às políticas comportamentais quanto a cada modelo fixado. As perdas são uniformemente limitadas nesse menu. Para uma família J, a função robusta é o supremo de funções lineares na distribuição privada de políticas. O valor é o supremo dos valores de mestres finitos de pares (i,M): de fato, para qualquer t<V(J), os conjuntos fechados do simplex definidos por risco <=t para cada par têm interseção vazia; compacidade fornece uma subfamília finita com interseção vazia. A dualidade minimax finita fornece um prior lambda_{i,M} sobre esses pares. Escolha J que realiza A_ell (podemos completá-la a ell por monotonicidade) e um prior finito cujo valor D se aproxima de A_ell. Para cada plano e, o valor de Bayes B_e é a soma de riscos Bayes locais nas folhas e custos esperados penalizados. D=min_e B_e.

Agrupe as massas dos pares por cenário i e estado terminal em cada folha. Em uma folha, a função não normalizada f_i(a)=sum_{M,x} lambda_{i,M} P_{i,M}(folha,x) ell_x(a) é convexa poliédrica e não negativa. No minimizador comum a*, há subgradientes u_i de f_i com soma zero. A decomposição cônica do vetor de coeficientes todos iguais a 1 no cone {z>=0: sum_i z_i u_i=0} em raios extremos fornece componentes de suporte <=r+1 (inclui u_i=0), que somam os coeficientes originais. Cada componente tem mínimo em a*, e peso sum_i z_i f_i(a*)>=0. Ao restringir a uma subfamília S, a soma dos pesos de componentes inteiramente contidos em S não supera o Bayes restrito. Os custos penalizados geram componentes singleton. Para L1, decompor por coordenadas escalares resulta em suportes <=2. Assim obtemos medidas de hiperarestas c_e(T) de massa B_e. Esta construção opera sobre i agrupado: não conta pares cenário–modelo como vértices adicionais.

Se D>0, tome o produto das medidas de probabilidade c_e/B_e, multiplicado por D, e projete cada tupla de hiperarestas na sua união. Resultam pesos W_T>=0, soma D, suporte |T|<=d. Para qualquer S, sum_{T subset S} W_T <= min_e sum_{T subset S} c_e(T) <= F(S), onde F(S) é o Bayes não normalizado restrito. A primeira desigualdade segue de D<=B_e e produto de probabilidades <=cada marginal. Denote lambda(S)=sum_{i in S,M} lambda_{i,M}. Então lambda(S) A_k>=F(S) para |S|=k; inclui lambda(S)=0, quando F(S)=0. Tomando S uniforme de tamanho k em J, E lambda(S)=k/ell e P(T subset S)=binom(k,|T|)/binom(ell,|T|). Segue A_k >= sum_T W_T binom(k-1,|T|-1)/binom(ell-1,|T|-1). A razão decresce com |T| e |T|<=d. Tome D tendendo a A_ell. Se D=0 a desigualdade é trivial. QED.

## Teorema 2 (testemunhas separadas)

Para k_e>=r+1, sum_e k_e<=k, vale A_k >= A_ell/[sum_e binom(ell-1,r)/binom(k_e-1,r)]. Para L1, use r=1. Prova: para cada plano, a decomposição acima e a média combinatória dão uma subfamília S_e de tamanho k_e e um prior restrito normalizado cujo Bayes naquele plano >=D b_e, b_e=binom(k_e-1,r)/binom(ell-1,r). Misture estes priors com pesos proporcionais a 1/b_e. O Bayes de qualquer plano é pelo menos sua contribuição própria (perdas não negativas; ínfimo de soma >= soma dos ínfimos). A união dos S_e possui <=k cenários. Tome D aproximando A_ell. A distribuição equilibrada de k_e maximiza esta cota, pois o recíproco do binomial é discretamente convexo no domínio (razões sucessivas crescentes e valores decrescentes).

## Teorema 3 (correção orçamentária certificada)

Para um mestre finito admissível, sejam lambda>=0 de massa 1, mu>=0 multiplicadores de custo, ambos indexados por pares cenário–modelo. Seja G=inf_pi sum lambda R + sum mu C >=0, Bmu=sum mu B. Para restrição S, F(S) é o mesmo Bayes bruto com os dois pesos restritos. A decomposição acima aplica-se ao bruto, pois o custo esperado adicional contribui pesos singleton não negativos. Para políticas factíveis em S, lambda(S) V(S)>=F(S)-Bmu(S) (se lambda(S)=0, a desigualdade necessária é F(S)<=Bmu(S)). Consequentemente, com b_{k,ell,d} a razão binomial,

A_k >= max(0,b_{k,ell,d} G-Bmu).

O refinamento substitui b G por sum_T W_T b_{k,ell,|T|}. A cota direta por cenário restrito é (F(S)-Bmu(S))/lambda(S) quando lambda(S)>0. Se lambda(S)=0 e F(S)>Bmu(S), S é inviável. Para uma testemunha de inviabilidade (lambda=0, mu de massa 1), b G>Bmu implica que existe subfamília de ordem <=k inviável. Estes são resultados de transferência de certificados, não uma afirmação de dualidade forte contínua com orçamento arbitrário. A lei multiplicativa sem correção não se aplica ao caso restrito: o orçamento pode produzir inviabilidade coletiva.

## Implementação

`robust_cardinal_law(model)` aceita `conditional_robust` (fixed, rectangular, tv), `nonrectangular_robust` (segmento afim), `divergence_robust` (W1, KL nas duas orientações). Encapsula o trabalho robusto existente; o verificador revalida todos os modelos testemunhas, priors, políticas e limites originais. Para cada cardinalidade presente, seleciona a subfamília de maior cota inferior do mestre; calcula exatamente F(S) para todas as restrições da testemunha agrupada. Também é possível usar `profile=False`: só o problema global é resolvido; a verificação das restrições de seu prior não equivale a resolver os subproblemas minimax.

A proposta LP de hiperarestas busca uma medida não negativa de suporte limitado a d com sum_{T subset S} W_T <=F(S) para todas as S; racionalização seguida de redução por fator comum assegura viabilidade. O verificador verifica diretamente todas as desigualdades, sem depender da otimização numérica. A proposta favorece suportes pequenos mas não certifica a optimalidade do acoplamento. Se massa <G, apenas a massa efetivamente verificada entra no refinamento; a lei uniforme continua válida pela prova. O menu de decodificadores é o exato da versão 1.6.6. O relatório distingue cota inferior, limite superior, inviabilidade e perfil integral ou somente global. KL permanece intervalar quando necessário.

Limites: 8 cenários, 128 planos e estimativa de trabalho explícito de 50 milhões de operações de combinação (não uma cota de tempo). Se ultrapassados, a decomposição explícita é omitida; a lei uniforme, quando aplicável, permanece disponível. Os contratos robustos originais também se aplicam. Não há generalização automática para horizonte infinito, custo médio ou políticas sem recordação perfeita. Não há alegação de prioridade bibliográfica ou validação externa. Os controles são sintéticos.
