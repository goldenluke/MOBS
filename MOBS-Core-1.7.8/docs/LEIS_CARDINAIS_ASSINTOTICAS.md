# Leis cardinais em horizonte infinito e regimes assintóticos sem desconto

MOBS Core 1.6.20. Extensão independente de domínio. Todas as experiências são controles abstratos; não constituem validação empírica nem demonstração de prioridade bibliográfica.

## 1. Contrato e distinção de critérios

Estado oculto finito X_t, ações a, observações o e kernel conjunto M_a(x;o,y). Uma etapa cobra a perda do decodificador antes da transição, mais gamma vezes o custo da ação. A perda computacional de `robust_average` é |d-g_x|/s_x, s_x>0, com decodificadores escalares, custos não negativos e alvos finitos. O limite superior por etapa M é a maior perda em um alvo extremo (clip ao intervalo de alvos) mais o maior custo penalizado. Não há restrição adicional de orçamento esperado.

Se R_T(pi,i,M) = E[sum_{t=0}^{T-1} L_t]/T, distinguem-se:

- Cesàro pontual robusto: V_C(J)=inf_pi max_{i in J} sup_M limsup_T R_T(pi,i,M).
- Cesàro uniforme robusto: V_U(J)=inf_pi max_{i in J} limsup_T sup_M R_T(pi,i,M).
- Abel normalizado: V_beta(J)=inf_pi max_{i in J} sup_M (1-beta) E sum_{t>=0} beta^t L_t, 0<=beta<1.

A primeira ordem de supremo/limite é a definição principal. V_C <= V_U. Para catálogos persistentes finitos, sup e limsup comutam (para cada política); para conjuntos contínuos ou classes de estratégias não estacionárias a troca não é automática. Na ambiguidade retangular, M denota uma estratégia de seleção de linhas admissíveis, não necessariamente um kernel homogêneo fixado. O adversário conhece o estado e o histórico de aquisição e a ação realizada; não se supõe que conheça a aleatorização privada futura ou que possa alterar kernels em função de decodificadores que não participam da aquisição. A avaliação de caudas retangulares admite a divulgação da memória e da escolha do controlador ao adversário, produzindo um limite superior possivelmente conservador. Toda testemunha inferior utiliza um kernel homogêneo admissível ou uma mistura de cenários-modelos testemunhas. Um fechamento de cotas prova optimalidade sobre a classe ampla de políticas, não somente no catálogo de caudas.

Para cada critério, A_k=max_{1<=|J|<=k} V(J). Não se infere convergência de V_beta a partir de um conjunto finito de descontos. Não se troca infimum sobre políticas, supremo sobre modelos e limite sem hipóteses.

## 2. Lei cardinal construtiva para menus infinitos finitos

**Teorema.** Seja L um conjunto de ell cenários. A aquisição utiliza um menu comum de q planos completos determinísticos, eventualmente de duração infinita, escolhidos privadamente no início por uma distribuição p. Cada plano pode ser uma regra adaptativa de ações em históricos; condicionado ao plano, o kernel e a evolução das observações não dependem dos decodificadores. O decodificador conhece o plano e o histórico. As perdas de recuperação ell_x(a) são convexas, não negativas, em domínio convexo A subset R^r; a aquisição tem custo não negativo e aditivo. Admitem-se históricos finitos contáveis, decodificadores determinísticos ou aleatorizações substituíveis por médias condicionais, e risco limitado. A classe de kernels admissíveis é comum (pode ser infinita) e não há restrições específicas adicionais de viabilidade por cenário. Então, com d=q(r+1), para d<=k<=ell,

    A_k >= binom(k-1,d-1)/binom(ell-1,d-1) A_ell.

A lei vale para somas finitas, somas descontadas, Cesàro pontual e Cesàro uniforme, sob a classe de planos declarada. Custos podem ser incluídos nos mesmos pesos. Para perdas separáveis coordenada a coordenada sobre uma caixa/produto de intervalos, d=2q, pois cada coordenada admite Helly unidimensional. Não se aplica o limiar com q igual ao número de ações quando as políticas permitem infinitos planos adaptativos completos diferentes. Com uma única ação obrigatória, q=1. No caso cego com transição independente da ação e observação comum sem informação, a aquisição mais barata também reduz a q=1.

**Prova.** Para cada k-subconjunto J de L, escolha uma política pi^J de risco em J no máximo A_k+epsilon, com pesos p_e^J. Defina w=1/binom(ell-d,k-d). Para cada e escolha S_e de r+1 cenários minimizando m_e=sum_{J superset S_e} w p_e^J. A união U dos S_e tem tamanho <=d. Logo sum_e m_e >= sum_{J superset U} w sum_e p_e^J >=1. Escolha p_e=m_e/sum_e m_e (se m_e=0, o plano não é usado).

Fixe e, t e um histórico realizável. Denote a^J os decodificadores dessa posição. Para cada cenário i considere o conjunto convexo C_i de a em A que satisfaz, para todos os estados x,

    p_e ell_x(a) <= sum_{J ni i} w p_e^J ell_x(a^J).

Qualquer r+1 conjuntos têm interseção: para S com r+1 índices, a média ponderada dos a^J, J superset S, com pesos w p_e^J normalizados, satisfaz todas essas desigualdades por Jensen, pois a massa total é pelo menos p_e e as perdas são não negativas. Helly implica interseção de toda a família. Para cada histórico, selecione um a nessa interseção (históricos contáveis evitam questões adicionais de seleção mensurável). Para perdas separáveis, use S de dois cenários e interseção de intervalos em cada coordenada; os mesmos p_e servem a todas as coordenadas. Para custos comuns a cada plano, p_e<=sum_{J ni i} w p_e^J também assegura a desigualdade.

As trajetórias sob um plano e kernel têm a mesma lei, independentemente do decodificador. Logo, em cada t e para cada i,M, a perda esperada agregada é no máximo sum_{J ni i} w vezes a perda esperada das respectivas políticas. Somar no tempo, aplicar normalização e usar subaditividade de limsup e suprema fornece, nos quatro critérios, R_i(pi)<=w binom(ell-1,k-1)(A_k+epsilon). A identidade combinatória do fator é binom(ell-1,d-1)/binom(k-1,d-1). Tome epsilon->0 e maximize sobre L. QED.

O teorema é uma nova demonstração construtiva dentro do Core; Helly, Jensen e os argumentos de agregação são ferramentas clássicas. Não se afirma prioridade científica externa. O método não exige dualidade minimax em espaços infinitos de políticas. Para q fixo e cardinalidades pequenas, a implementação produz decodificadores L1 racionais por interseção explícita de intervalos, com verificação ponto a ponto. Ela recebe tabelas comuns de slots por plano (por exemplo, fases ou uma partição finita do histórico); não inventa uma dinâmica que não foi fornecida. A generalização a perdas convexas não separáveis é teórica nesta versão.

## 3. Lei aditiva e aproximação descontada

Para qualquer classe comum de políticas fechada por misturas privadas e perdas por etapa <=M, misture uniformemente políticas aproximadamente ótimas dos k-subconjuntos de L. Um cenário pertence a k/ell das escolhas. Seu risco é <=(k/ell)A_k+(1-k/ell)M. Logo

    A_k >= max(0,(ell A_ell-(ell-k)M)/k).

Vale para os três critérios normalizados (supremum/limsup subaditivos). Esta lei independe de q.

Para H etapas de um problema descontado, o truncamento normalizado perde no máximo M beta^H. O número de planos de aquisição necessários é q_H, com q_1=1 e q_{H+1}=sum_a q_H^{|O_a|}; a última ação pode ser a de menor custo, já que não afeta perdas posteriores no truncamento. A lei escalar/L1 fornece

    A_k^beta >= b(k,ell,2q_H) max(0,A_ell^beta-M beta^H).

Aqui b é a razão binomial, zero se k<2q_H (e vale 1 para k=ell). O algoritmo toma o máximo das cotas não triviais. Com uma ação q_H=1 para todo H; o limite H->infinito recupera a lei exata, também provada diretamente pela seção 2. Não se usa o número de ações como número de planos para políticas gerais.

## 4. Avaliação exata de cadeias e controladores finitos

Um controlador fixado induz uma cadeia finita no estado aumentado z=(x,j), com j memória. Seja P a transição e r a perda por etapa. A equação de ganho e viés é

    g=P g,
    g+h=r+P h.

A computação separa classes fechadas recorrentes, calcula suas medidas estacionárias, resolve o sistema de absorção dos transientes e ancora uma coordenada do viés em cada classe fechada. Não se pressupõe uma única classe ou aperiodicidade. Todas as equações são verificadas em frações racionais. Em particular

    E_z sum_{t<T}r(Z_t)=T g(z)+h(z)-E_z h(Z_T).

Portanto o erro médio é <=span(h)/T, mesmo em cadeias periódicas. A prova de unicidade de g decorre da média temporal; h não precisa ser único, daí as âncoras. Para 0<=beta<1, a identidade resolvente implica

    |(1-beta)(I-beta P)^(-1) r - g| <= (1-beta) span(h) (coordenada a coordenada).

Com efeito r=g+(I-P)h, Pg=g, e a parcela de viés normalizada é (1-beta)[h-(1-beta)(I-beta P)^(-1)Ph], cuja expressão entre colchetes difere de h por uma média convexa de valores de h.

### 4.1. Adversário retangular

O verificador aceita g,h quando para todas as linhas admissíveis p do estado aumentado z,

    p.g <= g(z),
    r(z)+p.h <= g(z)+h(z).

A primeira desigualdade torna g(Z_t) um supermartingale em esperança. A segunda telescopa e fornece E sum r <= T g(z)+span(h), inclusive sob seleção de linhas dependente do histórico. Para TV, o suporte de uma linha é calculado racionalmente por transferência de massa, independentemente da proposta numérica. Para hull de linhas, examinam-se os vértices fornecidos. Se há uma linha admissível escolhida por estado com ambas as igualdades, a cadeia testemunha atinge g, provando o valor da cauda sob divulgação de memória. A proposta usa iteração de políticas descontadas em uma lista finita de descontos próximos de 1, calcula o ganho e viés da cadeia proposta e tenta ajustes h+K g; não pressupõe que isso sempre encontre uma política Blackwell ótima. Quando a verificação não fecha, g=M 1, h=0 é um limite superior seguro. Nenhuma alegação geral de optimalidade da política infinita se baseia apenas na cauda.

### 4.2. Prefixo e controlador

O prefixo tem H etapas explícitas e escolhe adaptativamente uma cauda do catálogo. Como H é finito, seus custos desaparecem na média. A LP de realização propõe uma política para as folhas e aquisições do prefixo; o verificador propaga os ganhos pelas transições racionais e computa U. Para catálogos persistentes, a avaliação é modelo por modelo, sem revelar o modelo ao decisor. Para retangular, usa as supersoluções de cauda e o suporte adversarial de cada linha. Para T>H, o limite uniforme é U+(HM+max span(h))/T. O relatório indica a constante `uniform_time_allowance`.

### 4.3. Relaxação inferior por informação adicional

Fixe um modelo admissível B. Revele o modelo e estado anterior ao decisor. A menor perda após a observação o é a mediana ponderada em g, e o custo da ação anterior é conhecido. Defina r_B(x,a)=sum_o min_d sum_y M_a^B(x;o,y) ell_y(d)+gamma c(a), e P_a^B(x,y)=sum_o M_a^B(x;o,y). Se para todo x,a

    P_a^B g >= g,
    r_B(x,a)+P_a^B h >= g(x)+h(x),

então, para qualquer política original, o risco médio é >=I_i g. A realocação temporal do custo (t-1) e perda (t) afeta somente fronteiras na média. A proposta resolve a relaxação completamente observada por otimização de ganho/viés com sinal invertido; fallback constante é seguro. O verificador testa todas as ações, sem confiar na convergência da proposta. O máximo sobre cenários e testemunhas é uma cota inferior. Testemunhas cegas admissíveis fornecem uma segunda cota inferior, pela seção 5. D=U prova optimalidade global, incluindo políticas de memória arbitrária.

## 5. Redução exata para processos cegos periódicos

Para catálogo persistente finito, suponha M^m_{a,o}=p_a(o)P^m, com p_a comum a modelos e estados, e P^m independente da ação. As observações não informam sobre o estado nem o modelo. A ação de menor custo é suficiente. Cada cadeia tem classes fechadas com períodos p, computados pelo máximo divisor comum dos comprimentos de ciclos (diferenças de níveis em arestas). Seja L o MMC desses períodos em todos os modelos. Cada (P^m)^L tem classes fechadas aperiódicas, e sua matriz de projeção ergódica E^m é computada aplicando as equações de ganho aos vetores indicadores.

    I_i (P^m)^{tL+j} -> I_i E^m (P^m)^j.

Para qualquer prior sobre (i,m), a perda mínima média assintótica é a média das medianas ponderadas de cada fase. Um decodificador periódico, com período L, fornece limite superior. O minimax se reduz assim a uma LP finita: pesos de decodificador para cada fase, restrições de risco sobre (i,m). O dual é um prior sobre (i,m); seu valor de Bayes é recomputado por medianas racionais. A prova inferior vale mesmo para políticas dependentes de todo o histórico e do relógio: cada etapa tem perda de Bayes no mínimo a mediana do posterior que, pela fatoração, não contém informação observacional; as massas convergem às fases, e os erros de aproximação têm média zero. O pior limsup domina qualquer média ponderada de riscos no catálogo finito. A prova superior usa a política periódica concreta. Nenhuma hipótese de mistura uniforme é necessária para a média pontual; o catálogo finito permite também a afirmação uniforme. Se o MMC >64 ou a fatoração falhar, o solucionador retorna ao mecanismo geral de cotas.

## 6. Ambiguidade contínua e falha de intercâmbio de limites

### 6.1. Envelope estrutural de caudas persistentes

Para um segmento afim P(theta)=(1-theta)P0+theta P1, theta em [0,1], o grafo de transição do controlador aumentado para 0<theta<1 é a união dos grafos extremos. Para cada estado inicial, toda cadeia finita atinge quase certamente uma classe fechada recorrente. Assim o maior custo por etapa entre estados recorrentes alcançáveis é um limite superior para seu ganho. Nos dois extremos, calcula-se o ganho exato. O programa otimiza uma mistura de controladores completos escolhidos no instante zero usando três matrizes de cotas (extremos e interior). Isso é válido para o pior modelo persistente depois do limite, não para a troca sup/limsup. A proposta também avalia uma política de prefixo sob relaxação retangular; escolhe o menor limite superior pontual, sempre mantendo o tipo de certificado. A envoltória de suporte pode ser frouxa quando recompensas variam dentro de classes; não é solução geral por funções racionais paramétricas.

### 6.2. Contraexemplo de separação exata

Três estados A,B,C, alvos (0,1,0), inicial A, uma ação sem custo, observação constante. Para theta em [0,1], A vai a B com probabilidade theta e permanece A com 1-theta; B vai a C com theta e permanece B com 1-theta; C absorvente. Para todo theta>0 a fase B é transitória; theta=0 fica em A. O decodificador constante zero tem custo médio zero para cada theta. Assim V_C=0, certificado pelo envelope de suporte.

A probabilidade de B no instante t>=1 é t theta(1-theta)^{t-1}. O custo normalizado descontado desse decodificador é

    (1-beta) beta theta / (1-beta+beta theta)^2.

Seu máximo é 1/4 para beta>=1/2, atingido em theta=(1-beta)/beta. Para beta>=2/3 esse theta<=1/2. Para t=1 a probabilidade de B é <=1/2; para t>=2, seu máximo em theta é (1-1/t)^{t-1}<=1/2. Portanto zero é uma mediana em todas as etapas sob o modelo testemunha, e nenhum decodificador dependente do tempo melhora a perda média descontada nesse modelo. Logo V_beta=1/4 para todo beta>=2/3. A diferença entre V_C e o limite beta->1 é exatamente 1/4. O teste confere as somas resolventes exatamente em quatro descontos; a optimalidade para todos os descontos do intervalo decorre da demonstração. O solucionador descontado genérico mantém seus próprios intervalos, sem incorporar essa identidade especial artificialmente.

Também V_U>0: tome theta=1/T. Para T suficientemente grande, a mesma mediana zero minimiza toda perda por etapa; a média converge, por soma de Riemann, a integral_0^1 x exp(-x) dx=1-2/e>0. Mais geralmente, theta=a/T produz (1-(1+a)e^-a)/a. Se T theta->0, o custo médio tende a zero por t theta<=T theta; se T theta->infinito, a soma total da probabilidade de B é <=1/theta, logo a média tende a zero. O máximo sobre a>0 é o valor uniforme dessa construção, e é estritamente positivo. O verificador geral reporta um intervalo [0,1] para V_U neste controle; não afirma tê-lo fechado pelo argumento analítico. O script `examples/abel_separation.py` reproduz a avaliação descontada e as médias racionais finitas para theta=1/T.

## 7. Ponte certificada entre Abel e Cesàro

Quando o certificado de cauda fornece viés uniforme com amplitude B_h, um limite médio U implica uma cota descontada normalizada

    U_beta <= min(M, M(1-beta^H)+beta^H (U+(1-beta)B_h)).

O prefixo é limitado pelo cap, e a desigualdade robusta de ganho/viés controla a cauda. Para a relaxação inferior de estado anterior, com D_g=max_{i,B} I_i g_B e B_g a maior amplitude de viés dos modelos testemunhas, a mudança de fase temporal e a não negatividade do custo dão

    D_beta >= beta max(0,D_g-(1-beta)B_g).

De fato o desconto da perda no instante t+1 tem fator beta em relação ao custo do instante t, e a soma original domina beta vezes a soma realocada. O telescopamento descontado fornece a margem. O programa intersecta essas cotas com os certificados do solucionador descontado herdado e não aplica a ponte ao certificado de segmento por suporte (sem viés uniforme) nem à solução cega periódica (sem taxa calculada). Quando D_g=U, essas cotas provam convergência do valor global; não basta que uma cota inferior adicional de modelo cego feche o custo médio, pois sua taxa temporal não está representada pelo viés da relaxação. Para qualquer política com cadeia fixa, a equação de ganho e viés separadamente prova a convergência normalizada de seu próprio valor.

## 8. Perfis e transferências

`asymptotic_profile(model, discounts=(), full=True)` resolve todas as subfamílias (até oito cenários) para o custo médio e os descontos solicitados, com a mesma estrutura física. Reporta separadamente os perfis pontual, uniforme e descontado normalizado. `full=False` resolve somente a família global, até 30 cenários, e propaga limites por monotonicidade, leis cardinais e compressão de priors. Cada bloco de prior de um modelo pode ser comprimido conicamente preservando a massa inicial ponderada. Isso preserva o valor de Bayes (inclusive a parcela cega periódica e as relaxações descontadas). A união dos suportes transfere o limite inferior original para uma ordem menor; um limite superior global serve a todas as ordens. Os limites inferiores de genie por cenário também são transferidos à primeira ordem. Não há uma alegação geral de saturação em posto r para o limsup médio com infinitos planos. O perfil esparso de 30 cenários fecha as ordens 2..30 por testemunha de suporte 2, com a primeira ordem mantida intervalar. O programa não apresenta esse resultado como perfil completo exato.

A função `coefficient(k,ell,q,r,separable=True/False)` avalia a lei construtiva; `aggregate_policies(n,k,targets,policies)` agrega explicitamente as políticas L1 escalares e vetoriais. Cada plano tem uma tabela de slots comuns. O verificador testa todos os pares minimizadores das capacidades, pesos, intervalo de cada coordenada de cada slot e as desigualdades pontuais por meio da interseção racional, não apenas a igualdade de um resumo.

## 9. Reprodução

```python
from mobs.asymptotic import robust_average, asymptotic_profile
from mobs.asymptotic_benchmark import slow_segment, aggregate_control
from mobs.infinite_cardinal import aggregate_policies
from mobs.verify import verify_job

job = robust_average(**slow_segment())
print(verify_job(job)['bounds'])   # 0, 0
print(verify_job(job)['uniform_average_bounds'])  # 0, 1 (intervalo genérico)

job = aggregate_policies(**aggregate_control())
print(verify_job(job)['coefficient'])  # 1/10

job = asymptotic_profile({'models':[{'a':{'cost':0,'outcomes':{'*':[[1,0],[0,1]]}}}], 'g':[0,1]}, discounts=['1/2','3/4'])
print(verify_job(job)['average']['levels'])
```

CLI: `python -m mobs run examples/asymptotic.json --out result.json`; `python -S -m mobs.verify result.json`. Reproduzir toda a referência: `python -m mobs benchmark --out reference_new.json` e `python -S -m mobs.verify reference_new.json`.

## 10. Delimitações

- O solucionador de custo médio opera com perdas absolutas escalares, kernels homogêneos finitos, catálogo persistente, hull retangular, TV retangular ou segmento afim persistente. Para o adversário retangular admite seleção não estacionária de linhas na garantia superior. Não inclui, nesta versão, Wasserstein/KL média, ambiguidade multidimensional média geral, L2/suave média, custo esperado médio restrito, risco amostral quase certo ou regret.
- O catálogo de controladores não é exaustivo. Limites abertos permanecem intervalares. O prefixo é limitado pelos contratos herdados: 8 estados ocultos, até 30 cenários, até 8 ações e 8 observações, até 24 etapas e 3000 nós; controladores de até 8 estados de memória e 48 estados aumentados. Limites agregados também se aplicam. O menu de agregação L1 recebe até 12 cenários, 8 dimensões, 64 slots por plano, limitado pela quantidade de subfamílias e trabalho estimado.
- O cálculo de ganho e viés é exato para cadeia fixa. A busca de ganho robusto é uma proposta verificável com fallback; não é um algoritmo completo para POMDP médio geral. A garantia média uniforme é distinta da pontual. Não se infere igualdade geral entre Abel e Cesàro, nem que todos os valores de custo médio sejam atingidos por uma política estacionária.
- A lei construtiva geral é demonstrada para menus finitos de planos completos, não para menus arbitrariamente grandes de políticas adaptativas. O caso vetorial não separável está demonstrado mas não recebeu algoritmo de seleção geral; a implementação de agregação é L1 em caixa. A formalização Lean, revisão externa e investigação de originalidade permanecem pendentes.
