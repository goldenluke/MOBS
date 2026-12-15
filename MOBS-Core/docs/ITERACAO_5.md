# Iteração 05 — Dinâmica e topologia (1.5.0)

## 1. Modelo e contrato

Fases finitas t∈{0,…,T−1}, mesmo conjunto de históricos, alvos escalares g_i, escalas s_i>0 e alfabeto comum de m símbolos. K^t é estocástico por linhas. O alinhamento dos símbolos e históricos é hipótese do modelo. Não se assume que fases adjacentes sejam mais similares. Este módulo trata compatibilidade entre fases, não transições causais, tempo contínuo ou evolução de um sistema dinâmico.

L_ti(a)=∑_v K^t_iv |a_v−g_i|/s_i; R_t(a)=max_i L_ti(a); S_t=min_a R_t(a). Para ∅≠J⊆[T],

B(J)=min_a max_{t∈J}(R_t(a)−S_t).

O mínimo existe por truncamento ao intervalo comum dos alvos, compactez e continuidade. B(J)≥0, B({t})=0 e J⊆H implica B(J)≤B(H), pois os offsets locais são fixos. A igualdade B(J)=0 exige um decodificador simultaneamente ótimo em todas as fases de J; B(J)≤τ exige uma ação com regret local ≤τ em todas elas.

## 2. Complexos e filtragem

Para τ≥0, C_τ={∅}∪{J:B(J)≤τ} é um complexo simplicial abstrato. É crescente em τ, e ao maior nascimento torna-se o simplex completo. As faces são conjuntos de fases, não conjuntos de históricos. Para τ<0 consideramos apenas o complexo vazio (sem vértices).

C_τ é o nervo dos conjuntos convexos fechados A_t(τ)={a∈[min g,max g]^m:R_t(a)≤S_t+τ}. De fato, J pertence a C_τ se e somente se a interseção dos A_t para t∈J é não vazia. Pelo teorema clássico de Helly, toda não-face minimal tem cardinalidade ≤m+1. Isso não implica que todo complexo seja determinado por seus pares; o controle triangular mostra o contrário. O módulo não calcula o nervo aproximado por distâncias nem usa Vietoris–Rips.

## 3. Certificados de nascimento

Os LP locais produzem d_t≤S_t≤u_t. Empilhamos os históricos das fases em J e resolvemos o LP de regret com offsets u_t para obter limite inferior d_J, e com offsets d_t para obter limite superior u_J. A ordem dos offsets garante max(0,d_J)≤B(J)≤u_J; se os offsets coincidem, um certificado basta. Os vértices têm nascimento exato zero por definição. O verificador racional checa a cobertura de todos os subconjuntos, os modelos e os certificados de ação/prior, inclusive os offsets.

A monotonicidade permite apertar intervalos: L(J)=max_{H⊆J,H≠∅}d_H, U(J)=min_{H⊇J}u_H (d_H truncado em zero). Os dois extremos são monótonos e L≤B≤U. Qualquer inconsistência é rejeitada. Para cada limiar há um complexo interno (U≤τ) e um externo (L≤τ), com C_in⊆C_true⊆C_out. Não-faces minimais do externo são incompatibilidades certificadas, mas podem não ser minimais no complexo verdadeiro quando há lacunas. O posto de H_p(C_in)→H_p(C_out) é uma cota inferior certificada para o número de Betti verdadeiro, pela fatoração através de H_p(C_true). Se todas as faces estão decididas no limiar, a cota é o Betti exato.

## 4. Persistência e verificador independente

Coeficientes em F_2, homologia ordinária (não reduzida), intervalos [nascimento,morte), barras de duração zero omitidas; morte None significa essencial. Ordenação por nascimento, dimensão e ordem lexicográfica garante faces antes de cofaces em empates. O gerador reduz a matriz de fronteira binária. O verificador NÃO importa esse gerador. Ele calcula bases de ciclos Z_p(K_s) e fronteiras Y_p(K_t) por eliminação sobre F_2; para s≤t, o posto da inclusão em homologia é

R_p(s,t)=dim(Z_p(K_s)+Y_p(K_t))−dim(Y_p(K_t)).

A multiplicidade de uma barra [b_i,b_j) é R(i,j−1)−R(i−1,j−1)−R(i,j)+R(i−1,j), com R(−1,k)=0. Para barras essenciais, R(i,last)−R(i−1,last). Os dois algoritmos precisam coincidir. O módulo não retorna representantes de ciclos nem cohomologia. `exact_diagram` só é publicado se todos os nascimentos fecham. Caso contrário, os diagramas de L e U são diagramas de duas filtragens auxiliares, não intervalos coordenados de barras do diagrama verdadeiro. O teste intervalar modifica um prior para produzir uma cota válida mais fraca e verifica essa distinção.

Se δ=max_J(U(J)−L(J)), qualquer uma das filtragens extremas está δ-intercalada com a verdadeira, por inclusões com deslocamento δ. O relatório fornece a cota de intercalação, não um emparelhamento de barras calculado. Pelo teorema usual de estabilidade de persistência para filtragens finitas, isso também limita a distância bottleneck dos diagramas correspondentes.

## 5. Estabilidade entre famílias

Para outra família alinhada de kernels H^t, mantendo g,s e o alfabeto, defina

η_t=max_i [max(g_i−g_min,g_max−g_i)/s_i] TV(K^t_i,H^t_i).

Para cada ação truncada, |R_t^K(a)−R_t^H(a)|≤η_t e |S_t^K−S_t^H|≤η_t. Logo, para J não vazio, |B_K(J)−B_H(J)|≤2 max_{t∈J}η_t (zero para singletons). Segue intercalação em ambos os sentidos com deslocamento 2 max_t η_t, ou zero se há apenas uma fase. A comparação usa TV exata dos kernels fornecidos, não uma inferência probabilística. A cota é também intersectada com a distância máxima possível entre os intervalos de nascimento, que pode ser bem menor. Quando todos fecham, a distância de supremo das funções de nascimento é calculada exatamente. Não é a distância bottleneck exata em geral.

## 6. Controle analítico de obstruções de ordem superior

Para p≥2, use p+1 fases, quatro históricos, alvos (0,1,0,1), escalas (1,1,1/2,1). Alfabeto: uma saída comum, p saídas x_j e duas saídas privadas. As primeiras duas linhas coincidem na saída comum em todas as fases; isso força S_t≥1/2. A terceira linha é determinística na saída x_j na fase j<p e privada na última fase. A quarta linha é privada nas primeiras p fases e uniforme sobre as p saídas x_j na última. As privadas permitem perda zero e a saída comum admite ação 1/2, logo S_t=1/2 em cada fase.

Para tolerância τ, as primeiras fases selecionadas exigem x_j≤1/4+τ/2, e a última exige média de x_j≥1/2−τ. Para J sem a última fase, B(J)=0. Se ela está presente e k outras fases são selecionadas, a maximização da média sobre [0,1]^p mostra

B(J)=max(0, ((3/4)k−p/2)/(p+k/2)).

A fórmula foi conferida em todas as faces dos três controles p=2,3,4 por teste automatizado separado. Para p=2: H1 [0,1/6). Para p=3: H2 [0,1/6). Para p=4: três barras H2 [0,1/22), uma H3 [1/22,1/6). Todos têm uma barra H0 essencial. São exemplos matemáticos, não reivindicações de prioridade ou descrição empírica de sistemas externos.

No controle de perturbação p=2, 1/4 da massa da terceira linha da fase 0 vai para a saída privada. O nascimento da face total muda de 1/6 para 5/38; distância suprema 2/57, cota TV bruta 1. A cota calculada dos intervalos exatos é 2/57. A mudança topológica no controle de cinco fases não depende de uma escolha de discretização de limiares: os nascimentos são valores racionais.

## 7. Reprodutibilidade e limites

6 trabalhos novos, 7 filtragens incluindo uma comparação, 81 certificados primal-duais adicionais exatos, 20 testes adicionais. 79 trabalhos anteriores, inclusive seus relatórios, regenerados sem diferenças JSON. Os contadores incluem LP locais e LP de faces; não são amostras independentes. O teste inicialmente esperado para p=4 era incorreto: o complexo não era a fronteira completa no limiar zero. Corrigimos a expectativa usando a fórmula analítica, preservando os resultados computacionais. Outro teste de serialização de um limite zero usava inteiro em lugar de Fraction; corrigido sem relaxar o verificador.

Limites: 1–7 fases, até 127 faces não vazias, limites empilhados de 500 linhas e 100000 células, até 64 limiares explícitos. O custo é exponencial no número de fases; a verificação por postos também pode ser cara. Perda absoluta escalar, alvos e escalas fixos. Sem filtragens multiparamétricas, zigzag, persistência contínua, otimização de codificadores por homologia, perdas vetoriais integradas ou formalização Lean. A aquisição adaptativa não faz parte desta distribuição. Não houve revisão por pesquisadores externos. Teoremas clássicos (Helly, nervo, redução de fronteiras, estabilidade) são usados como ferramentas; não se reivindica novidade dessas ferramentas.
