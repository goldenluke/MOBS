# MOBS 1.6.12 — Bolas condicionais de Wasserstein e KL

## Contrato e escopo

Seja p a linha nominal no alfabeto finito de pares (observação, estado seguinte), ordenado primeiro por observação e depois por estado. São admitidas as classes retangulares por histórico observável h, ação a e estado oculto x:

- `wasserstein`: W1_C(p,q) <= rho_x, com C métrica racional simétrica, diagonal nula, estritamente positiva fora da diagonal, desigualdade triangular. Por padrão C_ij=1(i!=j). Pode-se fornecer `metrics={"m": C}` por tamanho m do alfabeto conjunto; alfabetos de mesmo tamanho compartilham a métrica. O raio tem unidade da métrica.
- `kl_forward`: D(q||p) <= rho_x, isto é, orientação adversário/nominal.
- `kl_reverse`: D(p||q) <= rho_x, orientação nominal/adversário.

D(a||b)=sum a_j log(a_j/b_j), log natural, 0 log(0/b)=0, e +infinito se a_j>0=b_j. Os raios KL estão em nats; não são diretamente comparáveis numericamente aos raios W1. O adversário conhece o estado oculto e a ação realizada, e pode selecionar independentemente as linhas. O problema minimax usa uma política comportamental comum a todos os kernels, parada finita e perdas poliédricas racionais (escalares como vetores unidimensionais). O orçamento rígido vale em todos os ramos estruturais; a restrição de custo esperado vale para cada distribuição inicial e todos os kernels admissíveis. O pior kernel de custo não precisa ser o pior kernel de risco.

Implementação: `divergence_robust(trees=[tree], g=[[...],...], ambiguity=..., radius=..., metrics=..., initial=..., path_budget=..., expected_budget=..., profile=True, rounds=8, tol=0)`. A estrutura e as facetas seguem `conditional_robust`. Raios não negativos escalares ou por estado de origem, até 16 resultados conjuntos e 512 linhas condicionais após poda, limites anteriores para árvores, decodificadores e mestres. `tol` é tolerância do gap global, não relaxa o orçamento. Apenas horizonte finito e ambiguidade retangular; não há Wp geral, divergências sobre espaços contínuos, KL/W1 não retangular ou horizonte infinito integrado.

## W1: certificado exato de suporte

W1(p,q) é o mínimo de sum_ij T_ij C_ij sobre planos de transporte não negativos com marginais p,q. Portanto

max_{W1(p,q)<=rho} q·v = min_{t>=0} [rho*t + sum_i p_i max_j(v_j-t C_ij)].

A desigualdade superior decorre diretamente de q·v=sum T_ij v_j <= t*rho+sum_i p_i max_j(v_j-t C_ij). A igualdade segue da dualidade do LP finito de transporte com orçamento. A função dual é convexa, linear por partes; todos os pontos de quebra relevantes são interseções das retas v_j-t C_ij de uma mesma origem. O gerador enumera esses pontos e zero. Em um minimizador t>0, os transportes que escolhem, por origem, um destino maximizador de menor e maior custo têm custos a<=rho<=b (condição de subgradiente). Uma mistura convexa dos dois atinge rho, mantendo a igualdade dual. Para t=0, basta o transporte de menor custo entre os maximizadores. O certificado contém T, q e t; o verificador testa as marginais, custo, não negatividade e recalcula a cota dual. A execução de referência verifica também a igualdade na geração. Raio zero reduz à linha nominal.

Com métrica discreta C_ij=1(i!=j), W1=TV: a diagonal máxima é sum min(p_i,q_i), a massa restante pode ser transportada fora da diagonal. Mais geralmente d_min TV <= W1 <= diam(C) TV para alfabetos com pelo menos dois elementos. Assim W1 distingue a geometria dos erros, não só sua massa.

## KL: certificação racional de cotas superiores

A otimização usa um ponto de ancoragem u e multiplicador t>=0. O solucionador numérico SLSQP apenas propõe u. Nenhuma decisão de viabilidade ou igualdade depende desse resultado numérico.

**Orientação adversário/nominal.** q e u vivem no suporte S={j:p_j>0}, u estritamente positivo em S. Pela não negatividade de D(q||u),

D(q||p) >= sum_{j in S} q_j log(u_j/p_j).

Se l_j <= log(u_j/p_j), então para todo q admissível

q·v <= t*rho + max_{j in S}(v_j-t*l_j).

**Orientação nominal/adversário.** u é positivo onde p é positivo, mas q pode colocar massa fora do suporte de p. Pela convexidade de -log,

D(p||q) >= D(p||u)+1-sum_{j:p_j>0} p_j q_j/u_j.

Com L <= D(p||u), obtemos

q·v <= t*(rho-L-1)+max_j(v_j+t*p_j/u_j),

interpretando p_j/u_j como zero se p_j=0. Em ambos os casos t=0 fornece a cota trivial max v no domínio apropriado. O programa minimiza a cota em t por pontos de quebra de retas. O valor de um q admissível fornece uma testemunha inferior de suporte. Se a proposta não for comprovadamente admissível, contrai-se a proposta em direção a p, usando testes racionais de pertinência. A âncora para a cota superior não precisa estar na bola; precisa ter o suporte exigido. Raio zero implica q=p e é tratado exatamente.

### Logaritmos certificados

Para x>0, reduza por potências de 2 a y em [1,2]. Com z=(y-1)/(y+1),

log y = 2 sum_{k>=0} z^(2k+1)/(2k+1).

A soma dos primeiros 24 termos é uma cota inferior; o resto é no máximo 2*z^49/(49*(1-z²)). O mesmo vale para log 2, e a reconstrução de log x respeita o sinal da potência. As pontas são arredondadas para fora em grade de 10^-15. Toda aritmética do verificador é Fraction. Para pertinência KL, exige-se cota superior de D <= rho; a cota inferior não serve para declarar viabilidade. Se a aritmética não fecha o teste, não se aceita a testemunha. Isso pode deixar intervalos abertos mesmo para valores algébricos/racionais. Não há alegação de igualdade exata para valores transcendentes.

## Otimização de política, orçamento e perfil

Para uma política fixada, percorra a árvore de baixo para cima. Cada linha aplica a cota superior de suporte a valores superiores futuros. Monotonicidade garante que a raiz é uma cota robusta; no caso W1 as cotas de suporte propostas são exatas. As testemunhas q em cada linha podem ser combinadas em um kernel admissível pela retangularidade. São reconstruídos kernels separados para risco e custo. A avaliação robusta considera todas as escolhas da política e as linhas de probabilidade zero nominal continuam disponíveis onde a bola permite.

O mestre finito contém o nominal e os kernels testemunhas. O mestre é resolvido por forma de sequência com prior e multiplicadores de recursos; `verify_expected` avalia o certificado por Bellman racional. Seu limite inferior D é válido para a classe inteira por inclusão. Uma política com custos robustos verificados produz U. Se D=U, há ótimo global; se D<U, um intervalo; se o mestre prova violação inevitável do orçamento, o problema robusto é inviável; se não há política certificada e não há prova de inviabilidade, o resultado é unresolved. A enumeração de subfamílias mantém a classe de ambiguidade e retém os limites cardinais do módulo anterior. A quantidade de rodadas ou a tolerância não garantem convergência numérica ou fechamento global.

## Controles analíticos

1. Revelação perfeita binária: W1 discreta com raio 1/4 dá V=1/4, por decodificador da revelação e testemunha de canal binário simétrico. Com alfabeto conjunto nas coordenadas (0,2,5,7), o menor custo de mover massa para uma classe de perda unitária é 2, e V=1/8 (testemunha que perturba o estado mantendo a observação). A perda L1 de alvos (0,0),(1,1) dobra o valor.
2. KL adversário/nominal em linha determinística: q=p para qualquer raio finito, V=0. KL nominal/adversário: D(delta_j||q)=-log q_j, logo a massa fora do ponto original é <=1-exp(-rho). Para revelação binária perfeita, V=min(1/2,1-exp(-rho)): testemunha de perturbação simétrica para a cota inferior, revelação ou estimativa constante para a superior. O benchmark rho=1/4 preserva um intervalo racional em torno do valor transcendente.
3. Com observação binária de erro nominal 1/4, a KL em cada orientação altera a probabilidade de erro até atingir a fronteira da divergência binária (ou saturar em 1/2). Os controles rho=1/20 são intervalares.
4. Custo obrigatório em ramo de probabilidade nominal zero: KL adversário/nominal preserva zero; KL nominal/adversário admite custo positivo. O controle rho=1/4, orçamento 1/8, é inviável na segunda orientação. A aquisição opcional W1 com orçamento esperado 1/2 apresenta risco 3/8.

## Calibração estatística das bolas

`calibrated_radii(counts,alpha='1/20',anytime=True,metrics=None)` recebe uma lista de linhas de contagens, não necessariamente de mesmo alfabeto. Usa a cota TV simultânea anterior com N visitas, R linhas e m resultados. A bola Wasserstein tem raio diam(C)*epsilon_TV por W1<=diam*TV. Para a KL nominal/adversário, com p_hat empírica, a desigualdade de tipos dá

Pr(D(p_hat||p*)>rho) <= (N+1)^m exp(-N*rho).

Assim rho=[m log(N+1)+log(R/alpha)]/N é válido por união para amostragem de tamanho fixado. Para validade simultânea em todas as visitas, substitua R/alpha por R*N*(N+1)/alpha. A implementação usa cotas racionais superiores dos logaritmos. A validade pressupõe linhas estacionárias, amostras rotuladas de cada linha, alfabeto finito conhecido, e coleta previsível (a linha é selecionada antes do resultado). A cota vale para cada família de bolas simultaneamente em suas linhas, não conjuntamente entre as duas famílias sem dividir alpha. Em linha não visitada de alfabeto não trivial, W1 recebe raio diâmetro, KL retorna None (nenhuma cota finita declarada). KL adversário/nominal centrada em frequências sem suavização não é região de confiança geral: um evento não observado com probabilidade verdadeira positiva impossibilita a pertinência. Não há calibração automática dessa orientação. A função auxiliar não escolhe política nem estima métricas; os raios do planejador são por estado, e a integração manual deve usar o máximo sobre as linhas correspondentes a cada estado se necessário. O desenvolvimento não inclui estimação eficiente adaptativa de geometria ou raios ótimos.

## Reprodução e limites científicos

`python -m mobs run examples/divergence.json --out divergencia.json` e `python -S -m mobs.verify divergencia.json`. A extensão usa teoria clássica de transporte ótimo e convexidade de entropia relativa; não afirma prioridade bibliográfica. O verificador compartilha contratos e aritmética racional com o gerador, mas não importa SciPy/NumPy. Controles sintéticos não são validação empírica nem estudo de cobertura observada. Os testes com LP numérico são verificações cruzadas, não substituem os certificados racionais. A generalização de W1/KL a horizonte infinito, ambiguidade persistente, aprendizagem automática por essas bolas, comparação estatística de eficiência, e formalização em assistente de provas estão pendentes.
