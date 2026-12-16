# Aprendizagem contínua com exploração ótima (MOBS Core 1.6.22)

## 1. Escopo e contratos

Esta extensão resolve problemas de exploração de famílias paramétricas **contínuas** em horizonte finito. "Ótima" significa que a política minimiza o pior risco no problema declarado quando o certificado fecha exatamente; caso contrário, o resultado é um intervalo rigoroso de optimalidade. Não se afirma uma solução geral para aprendizagem de POMDPs, regret, horizonte infinito ou parâmetros que variam no tempo. As contribuições são integrações matemáticas e computacionais ao MOBS; prioridade bibliográfica não investigada.

Considere estados físicos finitos x,y, ações a, observações o e custos c_a>=0, independentes do parâmetro. A inicial I é conhecida. A família de kernels conjuntos é

    M(theta)_{a,o}(x,y) = sum_b B_b(theta) M^(b)_{a,o}(x,y),

com theta em um subconjunto compacto Theta da caixa [0,1]^d, definido por desigualdades polinomiais racionais. Os B_b são pesos de Bernstein tensoriais de graus d_j, não negativos e somando um. Cada controle M^(b) é estocástico conjuntamente sobre (o,y). A mesma theta é usada em todos os passos e episódios. Não há resorteio do controle b persistente a cada trajetória: a interpolação define um kernel fixo para theta. O processo é parcialmente observado e toda ação é escolhida a partir do histórico de ações e observações, nunca a partir do estado físico ou do parâmetro verdadeiros. Os custos são comuns aos controles.

A extensão reutiliza a filtragem polinomial, a certificação Bernstein e a região de confiança sequencial de [APRENDIZAGEM_ATIVA_ESTADOS_OCULTOS.md](APRENDIZAGEM_ATIVA_ESTADOS_OCULTOS.md). O log possui episódios com reinício conhecido na inicial I. Uma lista de episódios representa reinicializações distintas; dentro de um episódio há continuação. Um episódio vazio final representa reinício sem observação adicional. Os pontos da mistura de referência e o modelo devem ser fixados antes da coleta. A mistura não é um prior frequentista sobre a verdade e não pode ser escolhida retrospectivamente para melhorar a confiança.

## 2. Inferência e continuação sem reinicialização

Para o log h, defina w_x(theta)=P_theta(h,X=x) e L(theta)=sum_x w_x(theta). A atualização por uma ação observada é w <- w M(theta)_{a,o}. No início de cada episódio substitua w por L I, preservando L. Os fatores de escolha de ações, de reinício e de parada são comuns entre os modelos quando previsíveis a partir do histórico e de aleatoriedade independente. Eles cancelam nas razões de verossimilhança. Se uma política usar informação oculta não registrada, este contrato não se aplica.

Se Q é a mistura uniforme de parâmetros de referência fixados previamente, Lbar_t é sua verossimilhança do prefixo t. Sob o modelo verdadeiro, Lbar_t/L_t é supermartingale não negativo com inicial um, pois a expectativa condicional da próxima razão soma as probabilidades de Q somente sobre o suporte de P_theta. Ville fornece, simultaneamente para todos os prefixos,

    Theta_T = {theta in Theta : L_t(theta) >= alpha Lbar_t, t<=T},
    P_theta(theta in Theta_T para todo T) >= 1-alpha.

A implementação conserva todas as desigualdades. No modo `continuation=True`, planeja a partir da distribuição b_x(theta)=w_x(theta)/L(theta), sem substituir b por I. Exige Lbar_T>0, garantindo L>=alpha Lbar_T>0 em Theta_T. Sem log, L=1. Falta de suporte da mistura de referência é rejeitada na continuação; ausência de uma testemunha racional também interrompe o contrato, sem declarar a região vazia. Em `continuation=False`, a próxima trajetória começa em I, mas o domínio Theta_T permanece. Assim, o denominador é L no primeiro modo e 1 no segundo.

A garantia de cobertura é sobre o processo de coleta e não uma probabilidade condicional de 95% para um log fixo. Dado um log cujo conjunto contém a verdade, um limite superior do risco robusto é um limite do risco condicional futuro do modelo verdadeiro. Se houver replanejamento após nova observação, trata-se de outro problema condicionado ao novo log. A política anterior não é presumida dinamicamente consistente; o certificado antigo cobre sua execução, não qualquer política posteriormente substituída.

## 3. Problema minimax e decodificadores

Com horizonte máximo H e parada opcional ou obrigatória ao final, minimize

    V = inf_pi sup_{theta in Theta_T} E_theta^pi [
          sum_j v_j (a_j-theta_j)^2
          + lambda |b-g(X_tau)|/s(X_tau) + gamma C_tau | h ],

onde v_j, lambda, gamma >=0, s(x)>0, a in [0,1]^d, b no intervalo entre o menor e o maior alvo g, e C_tau é o custo das novas aquisições. Os custos anteriores não são cobrados novamente. Há orçamento rígido por trajetória P e/ou orçamento esperado robusto B. A árvore contempla todos os ramos estruturais, inclusive de probabilidade zero. Com H obrigatório, se H min_a c_a exceder P ou B, nenhum plano pode ser factível. Nos demais casos, a sequência de ações de menor custo (ou parada imediata, se permitida) fornece uma política segura. Portanto, não se confunde falha do otimizador com inviabilidade.

A política de exploração pode aleatorizar as ações. Para comparação pré-fixada, sorteia uma sequência completa antes das observações e adapta apenas as estimativas terminais; com parada opcional, o comprimento também é escolhido antes das observações. Esta classe está contida na classe adaptativa.

### 3.1 Polinomialidade e razões

Se o histórico futuro contém t transições, suas massas não normalizadas são

    w_{h'}(theta) = w(theta) M(theta)_{a_0,o_1} ... M(theta)_{a_{t-1},o_t}.

No modo de reinício, w=I. Os graus por coordenada são no máximo (T+t)d_j no modo condicionado (T é o comprimento do log), e td_j no modo reinício. Para uma política com probabilidades e decodificadores fixos, os numeradores do custo e risco são somas de produtos destas massas com os pesos de realização da política e as perdas. A perda paramétrica aumenta o grau em no máximo 2 por coordenada. As razões R=N_R/L e C=N_C/L são contínuas sobre o domínio compacto porque o denominador tem piso estritamente positivo. No modo reinício são polinômios. O verificador reconstrói as massas e os numeradores, sem supor que posterior e parâmetro possam variar independentemente.

### 3.2 Mestre finito de forma de sequência

Cada escolha no histórico h tem variável de realização z_{h,c}, não negativa. A soma das escolhas na raiz é 1; nos demais nós é o peso da ação que gerou aquele histórico, independentemente da probabilidade de seu símbolo. Esta probabilidade já está incorporada nas massas w_h. Para cada parâmetro testemunha theta_i, as contribuições de risco e custo por escolha são constantes r_{i,h,c} e c_{i,h,c}; o mestre é um LP:

    minimize t
    sum_{h,c} r_{i,h,c} z_{h,c} <= t para todo i
    sum_{h,c} c_{i,h,c} z_{h,c} <= B para todo i, se houver B
    E z = e_root, z>=0.

O menu terminal paramétrico é inicialmente uma malha tensorial; para b, o menu dos alvos g contém medianas ótimas. A decisão de parada é uma única escolha contínua na árvore de certificação, representada no LP pela distribuição sobre decodificadores. Após a solução, convertem-se pesos em probabilidades comportamentais e substituem-se decodificadores sorteados por suas médias condicionais na parada. Pela convexidade da perda quadrática e da perda absoluta, esta operação nunca aumenta o risco para qualquer theta e não altera custos. Os decodificadores resultantes não precisam pertencer à malha.

## 4. Teoremas de aproximação e certificação

### Teorema 1 (erro de malha uniforme)

Se a malha tem espaçamentos máximos h_j e contém os extremos, seja V_G o ótimo com decodificadores paramétricos restritos à malha, permitindo aleatorização. Então

    V <= V_G <= V + (1/4) sum_j v_j h_j^2.

Prova. Arredonde a_j para os dois pontos vizinhos com probabilidades que preservam sua média. A variância é (a_j-l_j)(u_j-a_j)<=h_j^2/4. Logo E[(A_j-theta_j)^2]=(a_j-theta_j)^2+Var(A_j), uniformemente em theta. O arredondamento independente em cada coordenada não altera a aquisição. Para b, misture os alvos adjacentes preservando sua média; todas as funções |b-g(x)| são afins entre esses alvos, portanto a perda absoluta esperada é preservada exatamente. Aplique à política epsilon-ótima e deixe epsilon tender a zero. QED.

A malha dá um limite de erro uniforme, mas o certificado utilizado abaixo é mais forte: calcula o limite dual diretamente no contínuo, sem subtrair o erro de malha.

### Teorema 2 (dual contínuo de Bayes)

Para pontos admissíveis theta_i, prior lambda no simplex e multiplicadores mu_i>=0 (zero se não há orçamento esperado),

    D = max(0, inf_pi sum_i [lambda_i R_i(pi)+mu_i C_i(pi)] - B sum_i mu_i) <= V.

Prova. Para qualquer política factível, a média do risco não ultrapassa o pior risco, e a penalidade de custo líquida é não positiva. Tome ínfimo e use perdas não negativas. O ínfimo de Bayes é calculado exatamente em árvore finita. Em h, seja m_i(h)=sum_x w_{h,x}(theta_i)/L(theta_i). A massa de risco é A_h=sum_i lambda_i m_i(h); a massa de custo é B_h=sum_i mu_i m_i(h). Se A_h>0, o decodificador quadrático ótimo é

    a_j(h) = sum_i lambda_i m_i(h) theta_{ij} / A_h.

Isso vale também quando v_j=0 (a coordenada é indiferente). Para b, uma mediana ponderada com pesos sum_i lambda_i w_{h,x}(theta_i)/(L(theta_i)s_x) minimiza a perda. Se A_h=0, escolha qualquer decodificador admissível. A recursão compara o mínimo de parada com, para cada aquisição a, (gamma A_h+B_h)c_a + sum_o V_child(h,a,o). Custos rígidos são incorporados na estrutura. Todos os cálculos são racionais. QED.

O LP de malha somente propõe priors e multiplicadores; o verificador usa a recursão contínua. O ótimo do LP restrito não é tratado como limite inferior do problema contínuo. Os centros de Bayes enriquecem a malha dos próximos mestres. O algoritmo conserva o melhor dual admissível e a melhor política certificada. O número de iterações e o tamanho da malha são metadados, não certificados de que todas as propostas possíveis tenham sido exploradas.

### Teorema 3 (limite superior de razões de Bernstein)

Em uma caixa, represente N e L na mesma base tensorial de Bernstein (eleve graus quando necessário), com coeficientes n_b e l_b. Se L>=f>0 sobre o domínio, então

    N/L <= max(0,max_b n_b)/max(f,min_b l_b)

para numeradores não negativos no domínio. Se todos l_b>=0 e l_b=0 implica n_b<=0, também

    N/L <= max_{l_b>0} n_b/l_b,

desde que exista coeficiente l_b>0. Prova: use a partição da unidade; na segunda desigualdade, cada termo de N é <= r l_b B_b com r o máximo das razões, incluindo os termos com l_b=0. O máximo das cotas de caixas remanescentes é uma cota superior global. Descarte uma caixa apenas se algum polinômio de restrição possuir todos os coeficientes estritamente negativos. A avaliação em pontos racionais admissíveis dá testemunhas inferiores para o máximo. Subdivisão exata por de Casteljau preserva a cobertura, inclusive em domínios de dimensão inferior. QED.

O oráculo usa também as cotas elementares de perda e custo (domínio unitário, alvos limitados, H finito). Se uma proposta não respeita o orçamento B, o algoritmo pode misturá-la em pesos de realização com uma política segura. Se C_safe<=B<C_proposal (cotas superiores certificadas), a massa admissível da proposta é (B-C_safe)/(C_proposal-C_safe). A mistura mantém o orçamento e a média de decodificadores não aumenta risco. A política resultante é reavaliada. Quando a melhor cota dual D coincide com a cota superior U, o problema original contínuo, não o mestre, está resolvido exatamente.

### Teorema 4 (consistência de aproximações finitas ideais)

Fixe uma malha de decodificadores e uma sequência aninhada de testemunhas cuja união seja densa em Theta_T. O politopo de pesos de realização é compacto e o conjunto factível robusto é a interseção dos conjuntos factíveis dos mestres. Os valores dos mestres são não decrescentes e limitados pelo ótimo robusto da malha. Qualquer subsequência convergente de soluções tem limite que satisfaz as restrições em cada testemunha; por continuidade, satisfaz todas em Theta_T. Logo os valores convergem ao ótimo robusto da malha. Refinando a malha e aplicando o Teorema 1, obtém-se aproximação do valor contínuo. Esta afirmação é sobre uma sequência ideal densa, não sobre um número finito de iterações do gerador de cortes implementado. Se não há testemunhas racionais densas (por exemplo, componentes isolados irracionais), não há garantia de que a geração racional realize a hipótese. Cotas superiores continuam rigorosas sobre todo o domínio.

A implementação usa até 16 rodadas, busca adversarial de máximos e enriquecimento de centros de Bayes; não garante uma taxa de convergência nem fechamento de todo caso. O teste de factibilidade de orçamento pode ser conservador por causa de cotas intervalares; uma política segura é mantida. Para restrições esperadas justas, não se deduz convergência dos incumbentes robustos a partir do Teorema 4 sem uma análise adicional de viabilidade.

## 5. Desenho ótimo de experimentos de reinício para espaço contínuo

O problema anterior otimiza o risco finito de estimação. Esta seção otimiza um critério de separação de parâmetros, com episódios independentes e menu de palavras fixas. Seja P_theta^e(o) a distribuição conjunta da sequência de símbolos de uma palavra de ações e. Fixe epsilon>0 e considere o domínio de pares

    K_epsilon = {(theta,eta) in Theta^2 : ||theta-eta||_2^2>=epsilon^2}.

É compacto e semialgébrico. O escore polinomial de uma palavra é

    S_e(theta,eta) = sum_o (P_theta^e(o)-P_eta^e(o))^2.

O desenho ótimo é

    D* = max_{w in simplex} min_{K_epsilon} sum_e w_e S_e(theta,eta).

Para uma distribuição finita rho sobre pares admissíveis, U=max_e sum_i rho_i S_e(theta_i,eta_i) >= D*. Para qualquer w, uma cota inferior global do mínimo fornece L<=D*. A implementação usa um LP com pares testemunhas e um oráculo de Bernstein sobre o domínio dobrado; opcionalmente propõe uma identidade de Gram/ideal para certificar o mínimo. O verificador confere a distribuição, os pares, as desigualdades e a identidade exata sem SciPy. D*=0 indica que não há garantia positiva para o menu e a resolução epsilon escolhidos; não prova não identificabilidade de toda classe de experimentos possíveis. D*>0 é um certificado de separação uniforme nesta escala, não necessariamente identificabilidade pontual em todas as escalas. Custos não entram neste escore; escolha previamente palavras admissíveis. O planejador de horizonte finito trata custos diretamente.

### Teorema 5 (garantia amostral de estimação)

Se L>0 é uma cota certificada para o desenho w, a lei conjunta dos resultados públicos (e,o) é Q_theta(e,o)=w_e P_theta^e(o). Para pares separados por epsilon,

    TV(Q_theta,Q_eta) = (1/2) sum_e w_e ||P_theta^e-P_eta^e||_1 >= L/2,

porque |p-q| >= (p-q)^2 para probabilidades. Sejam N episódios iid de reinício, com sorteio público da palavra segundo o mesmo desenho fixo, e Qhat a lei empírica do alfabeto conjunto de tamanho K. Se Qhat satisfaz TV(Qhat,Q_theta)<=L/8 e um candidato eta satisfaz

    TV(Qhat,Q_eta) <= inf_{u in Theta} TV(Qhat,Q_u)+L/8,

então TV(Q_theta,Q_eta)<=3L/8<L/2, logo ||theta-eta||_2<epsilon.

Pela concentração de Hoeffding em cada subconjunto do alfabeto, e união sobre 2^K subconjuntos, P(TV(Qhat,Q_theta)>t)<=2^K exp(-2Nt^2). Com b=ceil(log2(1/alpha)), basta o inteiro

    N >= ceil((K+b)/(2 (L/8)^2)) = ceil(32(K+b)/L^2).

A fórmula usa ln 2 <=1, por isso é conservadora. Ela garante a resolução epsilon, não o erro esperado mínimo nem o número mínimo de aquisições. Se L=0, não há garantia amostral por este argumento. O procedimento não é um teste anytime: N fixo, desenho escolhido antes dos novos episódios, episódios independentes e reinicializados. A garantia não se aplica automaticamente a uma trajetória única sem reset, adaptação do desenho dentro desses episódios, dados selecionados ou parada opcional.

### Estimador certificado

`fit_continuous_design` recebe as contagens de cada resultado público (uma linha por palavra e uma coluna por sequência de símbolos, na ordem do campo `outcomes`). Minimiza TV(Qhat,Q_eta) sobre Theta. Cada parcela da distância é valor absoluto de um polinômio; seu mínimo sobre uma caixa é limitado inferiormente pelo afastamento de zero do intervalo Bernstein. A soma das cotas fornece uma cota inferior para o mínimo, e pontos racionais admissíveis fornecem cotas superiores. Subdivisão e descarte provado permitem certificar o gap do ajuste. O campo `parameter_error_guarantee` só é emitido quando o tamanho N supera a cota amostral e o gap do ajuste é <=L/8. A validade estatística continua condicionada ao protocolo declarado; contagens não provam por si sós a independência nem o desenho aplicado. Ajuste exato não implica que a verdade seja conhecida exatamente.

## 6. Controles analíticos e reprodutíveis

### Bernoulli escalar

Sem observações, risco quadrático minimax 1/4: extremos 0,1 com prior simétrico dão o limite inferior; estimativa 1/2 dá o superior. Para n>=1 observações Bernoulli(p), K é a contagem de sucessos. O estimador (K+a)/(n+2a) com a=sqrt(n)/2 tem risco

    [n p(1-p)+a^2(1-2p)^2]/(n+2a)^2 = 1/[4(1+sqrt(n))^2],

constante em p. É também a média posterior do prior Beta(a,a); portanto é minimax (risco de Bayes igual ao risco constante). n=1 dá 1/16; n=2 dá (3-2 sqrt(2))/4. O solver certifica [3975/92672,1993/46464] para n=2, comparado ao radical por desigualdades racionais exatas. O resultado intervalar não é declarado igualdade algébrica. Para n=1, mesmo uma malha inicial somente com os extremos permite média condicional e enriquecimento até obter a ação ótima.

### Dois parâmetros e vantagem adaptativa

O estado inicial 0 permite uma sondagem que escolhe com probabilidade 1/2 um de dois grupos, armazena-o em estado oculto e revela seu identificador. Somente a ação correspondente ao grupo em fase 1 fornece um Bernoulli do respectivo parâmetro; ações incorretas não fornecem informação. Após a segunda ação, todos os modelos terminam em um estado absorvente. O risco é a soma de perdas quadráticas dos dois parâmetros. Use prior uniforme sobre os quatro cantos: após a sondagem, a política adaptativa identifica um parâmetro e não conhece o outro; risco de Bayes 1/4. Estime a coordenada observada pelo símbolo e a outra por 1/2. O risco global é

    (1/2) sum_j [theta_j(1-theta_j)+(theta_j-1/2)^2] = 1/4.

Para qualquer sequência fixa de comprimento dois, no máximo com probabilidade 1/2 há observação informativa de uma coordenada. Sob o prior dos quatro cantos, o risco é >= (1/2)(1/4)+(1/2)(1/2)=3/8. A mistura equiprovável das sequências sondar-esquerda e sondar-direita atinge esse valor com as mesmas estimativas (o risco de cada coordenada é 1/4 theta_j(1-theta_j)+3/4(theta_j-1/2)^2 <=3/16). O solver certifica os dois ótimos, e a vantagem 1/8.

### Outros controles

Com orçamento esperado 1/2, uma observação Bernoulli de custo 1 e parada permitida, a política que sorteia entre parar e observar com probabilidades iguais, estimando 1/2 quando para e o símbolo quando observa, tem risco constante 1/8. Prior uniforme nos extremos exige custo de pelo menos 1/2 de massa de observações para reduzir o risco inicial a 1/8, logo o valor analítico é 1/8. O algoritmo encontra a política, mas conserva a cota dual ligeiramente inferior (intervalo). Com penalidade de aquisição 1/4, parar com 1/2 é ótimo. Um intervalo paramétrico restrito [1/4,3/4] tem risco de estimação sem dados 1/16, que o programa mantém intervalar. A recuperação oculta binária após duas emissões ruidosas e uma aquisição futura tem risco conjunto 7/16; o modo de reinício é controlado separadamente, sem afirmar uma comparação causal entre experimentos de horizontes distintos. Interromper o refinamento com uma rodada e zero subdivisões mantém intervalo válido.

Para o desenho com um Bernoulli, S=2(theta-eta)^2, epsilon=1/2, D*=1/2, identidade de positividade exata, N suficiente 896 a 95%. Para dois sensores independentes com escore 2(theta_1-eta_1)^2 e 2(theta_2-eta_2)^2, o desenho equilibrado dá escore ||theta-eta||^2. Para qualquer w, um par separado por epsilon em uma coordenada de menor peso dá D<=2 min(w) epsilon^2<=epsilon^2. Portanto D*=1/4 com epsilon=1/2; N suficiente 4608. O controle sem dependência observacional de theta dá D*=0. Os ajustes usam contagens sintéticas prescritas, não dados coletados: para contagens (4000,12000), o ajuste Bernoulli é theta=1/4 com TV zero; (1,3) também tem ajuste exato mas tamanho insuficiente. O controle de dois sensores com 8 mil episódios e contagens de palavras equilibradas retorna (1/4,3/4), TV zero. Esses resultados verificam o algoritmo, não demonstram cobertura empírica de 95%.

## 7. API e execução

```python
from mobs.continuous_exploration import continuous_exploration, policy_table, replan_after_observation
from mobs.continuous_exploration_benchmark import branching_family, scalar_coin, sensor_family
from mobs.continuous_design import continuous_experiment_design, fit_continuous_design
from mobs.verify import verify_job

j = continuous_exploration(branching_family(), [1,0,0,0], [1,1],
                           horizon=2, grid=2, splits=8, compare_open_loop=True)
assert verify_job(j)['bounds'] == [1/4,1/4]  # Fraction(1,4) compares exactly to 0.25
print(verify_job(j)['open_loop']['bounds'])
print(policy_table(j)[0])
j1 = replan_after_observation(j, 'probe', '0')
print(verify_job(j1)['bounds'])

d = continuous_experiment_design(sensor_family(), [1], [1,1],
                                 [['left'],['right']], '1/2', splits=24)
print(verify_job(d)['sufficient_iid_episodes'])
f = fit_continuous_design(d, [[1000,3000],[3000,1000]], splits=24)
print(verify_job(f)['theta'])
```

`replan_after_observation` verifica a ação contra a primeira decisão da política adaptativa, acrescenta o par ao episódio correto, mantém as referências e reduz o horizonte e o orçamento rígido restantes por padrão. Se o plano original tiver orçamento esperado, requer que o usuário forneça explicitamente o novo orçamento esperado condicional (inclusive None se quiser removê-lo). Um orçamento esperado ex ante não é um orçamento disponível por trajetória. O replanejamento é um novo ótimo condicional; não certifica um regret de longo prazo nem a manutenção de toda garantia do plano original. Para executar o plano certificado sem alterações, use `policy_table` indexado pelo histórico observado.

### Limites de implementação

- Planejador: até 4 parâmetros, 16 controles Bernstein, 8 estados, graus até 4 por coordenada, 32 passos no log, horizonte futuro até 4, 1500 nós, 128 palavras fixas, 16 sementes iniciais, 128 testemunhas, 16 rodadas, 1024 subdivisões, 4096 células de tensor, 256 pontos de malha inicial e até 1024 pontos após enriquecimento; 50 mil colunas e um milhão de células parâmetro-coluna no LP. Sujeito aos limites herdados dos contratos. A dimensão e o número de controles limitam simultaneamente o tensor, não são garantias de escalabilidade para todos os extremos desses parâmetros. O domínio pode ter igualdades expressas como duas desigualdades, mas exige testemunhas racionais. Perda paramétrica quadrática diagonal e perda absoluta escalar de recuperação. Não é solucionador geral de norma L2 para estimativa de parâmetros nem de perdas paramétricas arbitrárias.
- Desenho de reinício: até 2 parâmetros (domínio dobrado de dimensão até 4), 32 palavras de comprimento até 4, 512 categorias conjuntas, 64 pares iniciais e 128 pares totais, 16 rodadas, 1024 subdivisões, Gram opcional de ordem 1 ou 2; exige par racional separado. A ordem dos resultados está no relatório, não deve ser inferida pelas frequências. Sem restrição automática de custos de palavras. A inferência de estado não é necessária para observar uma categoria de resultado.
- `continuous_exploration_contract.py` e `continuous_design.py` (funções de verificação) usam apenas a biblioteca padrão. LPs e propostas de Gram importam NumPy/SciPy somente nas funções geradoras. Verificação de cotas por recursão e subdivisão compartilha os contratos aritméticos com o gerador; independência do otimizador não equivale a formalização independente ou prova em Lean. Aumentar rodadas e subdivisões pode melhorar o gap, mas não garante igualdade racional. Todos os resultados são abstratos e sintéticos.

```bash
python -m mobs run examples/continuous_exploration.json --out continuous_result.json
python -S -m mobs.verify continuous_result.json
python -m unittest discover -s tests -p test_continuous_exploration.py -v
python -S -m mobs.verify reference.json
```
