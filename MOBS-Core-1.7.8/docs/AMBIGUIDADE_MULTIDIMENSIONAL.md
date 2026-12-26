# Ambiguidade multidimensional polinomial persistente

## Escopo e semântica

O módulo `multidimensional_robust` implementa um problema de aquisição adaptativa de horizonte finito. O parâmetro desconhecido `theta` pertence a um conjunto compacto não vazio `Theta = {theta in [0,1]^d: G_j(theta)>=0}`. A mesma escolha de `theta` governa todas as linhas de todos os kernels, em todos os históricos. A natureza pode escolher o cenário inicial e o parâmetro adversarial, mas não pode variar esse parâmetro durante a trajetória nem observar antecipadamente a randomização privada da política. Alvos, escalas, distribuições iniciais, custos, alfabetos e topologia são comuns; os kernels de observação e transição conjunta podem variar. O custo duro é estrutural, incluindo ramos de probabilidade zero. O custo esperado é exigido separadamente para todo cenário e parâmetro.

Para uma classe comum de políticas, o valor é `V(J) = inf_pi max_{i in J} sup_{theta in Theta} R_i(pi,theta)`, sujeito a `sup_theta C_i(pi,theta)<=B_i` quando há orçamento esperado. O perfil é `A_k=max_{1<=|J|<=k} V(J)`. O modelo base usa perdas poliédricas convexas e seu menu exato de decodificadores; `smooth_robust` e `l2_robust` integram a mesma família polinomial, com suas respectivas cotas contínuas. Não há probabilidade sobre theta nem interpretação automática de confiança estatística.

## 1. Contrato polinomial

### 1.1. Controles de Bernstein

Para `degrees=[b_1,...,b_d]`, as árvores de controle são fornecidas em ordem lexicográfica dos índices `0<=k_j<=b_j` (última coordenada varia mais rapidamente). Defina

$$B_{k,b}(\theta)=\prod_j \binom{b_j}{k_j}\theta_j^{k_j}(1-\theta_j)^{b_j-k_j}.$$

A árvore efetiva tem as mesmas ações e custos e cada linha é `M(theta)=sum_k B_{k,b}(theta) M^k`. Os coeficientes são não negativos e somam um em todo o cubo. Assim a estocasticidade é imediata mesmo quando duas árvores de controle são iguais. As árvores de controle NÃO são necessariamente modelos admissíveis: em domínio restrito, apenas as árvores avaliadas em parâmetros admissíveis podem entrar no mestre. Para graus unitários trata-se de interpolação multilinear; graus superiores são controles de Bernstein, não valores interpolados nos pontos `k/b`.

### 1.2. Pesos polinomiais gerais

Opcionalmente, `parameter_weights` fornece polinômios `w_b` com grau individual até o declarado, em vez da base de Bernstein. Deve valer identicamente `sum_b w_b=1`. Os pesos podem ser negativos, mas cada entrada da mistura `M(theta)=sum_b w_b(theta)M^b` precisa ser certificadamente não negativa em Theta. A soma das linhas é então identicamente um. O verificador usa coeficientes de Bernstein não negativos, múltiplos positivos de restrições, subdivisão global, ou certificados explícitos `probability_proofs`. Uma família válida mas não certificável pelos recursos atuais é rejeitada, não aceita por amostragem.

**Representabilidade algébrica.** Toda família de linhas estocásticas polinomiais racionais com topologia comum admite uma representação por mistura polinomial assinada de árvores estocásticas. Escolha em cada linha um resultado base e uma árvore determinística comum M0. Para cada linha e cada resultado não base, construa uma árvore que difira de M0 apenas nessa entrada (transferindo sua massa unitária). A diferença entre a família e M0 é a soma das diferenças dessas árvores ponderadas pelas probabilidades polinomiais não base. O peso de M0 é um menos a soma de todos os demais pesos. Isso prova a afirmação sem pressupor convexidade no espaço de árvores. A implementação impõe limites de dimensão, número de controles e graus, e requer provas de não negatividade. Não pretende aceitar toda representação polinomial possível.

Cada polinômio é uma lista de termos `{"powers":[e1,...,ed],"coefficient":"p/q"}`. Termos iguais são somados. Restrições são interpretadas como >=0, incluindo igualdades por pares de sinais opostos. Ao menos uma semente racional admissível é necessária; se omitida, tenta-se o centro e os vértices, conservando o primeiro admissível. Para domínios sem esses pontos, deve-se fornecer uma semente. O programa não decide automaticamente não vacuidade de domínios arbitrários. Conjuntos não compactos ou com desigualdades estritas não são aceitos como tais.

## 2. Polinomialidade de risco e custo

Fixe uma política comportamental p independente de theta. Em um nó h, seu risco condicional por estado é

$$R_h(x,\theta)=\sum_d p_h(d)\ell_x(d)+\sum_a p_h(a)[\gamma c_a+\sum_{o,y}M_{h,a}(x;o,y;\theta)R_{hao}(y,\theta)].$$

A mesma recursão para custo tem perda terminal zero e custo c_a sem gamma. As folhas são constantes. Indução sobre a profundidade dá grau individual <= H b_j para cada coordenada, e a agregação por distribuição inicial preserva isso. Isso vale para qualquer tabela terminal fixa, incluindo cotas racionais L2. A política pode depender do histórico observável, não diretamente do parâmetro. Sua média terminal de decodificadores também é fixa por histórico.

## 3. Oráculo global de Bernstein

Escreva `p(theta)=sum_alpha c_alpha theta^alpha`. Para grau D_j em cada coordenada, o coeficiente de Bernstein de índice k é

$$b_k=\sum_{\alpha\le k}c_\alpha\prod_j\frac{\binom{k_j}{\alpha_j}}{\binom{D_j}{\alpha_j}}.$$

Pela partição da unidade, min b <= p <= max b em todo o cubo. O mesmo vale após transformação afim de uma caixa. A implementação converte de forma separável por coordenada e subdivide cada fibra por de Casteljau em aritmética racional. Para uma caixa Q, descarta Q exclusivamente quando algum G_j tem todos os coeficientes de Bernstein estritamente negativos. Logo nenhuma caixa que contém ponto admissível é descartada. Igualdade na fronteira não autoriza descarte. Cada caixa retida fornece uma cota superior de p; o maior desses valores é U. Avaliações em sementes e pontos racionais de caixas só contribuem à cota L quando todas as restrições são satisfeitas exatamente. Portanto L <= max_Theta p <= U. O procedimento escolhe uma caixa de maior U, subdivide a maior largura entre coordenadas ativas e mantém a cobertura. Limites continuam válidos mesmo quando o orçamento de subdivisões termina.

**Convergência do limite superior.** Sob subdivisão exaustiva (ou best-first sem parar prematuramente), a largura nas coordenadas ativas tende a zero nas sequências de caixas refinadas. Os coeficientes locais convergem uniformemente aos valores locais de p e G em caixas de diâmetro tendendo a zero, por expansão polinomial. Se uma sequência de caixas retidas de limite superior > max_Theta p + eps persistisse, por compactação teria ponto de acumulação z; as cotas superiores dos G não negativas implicariam G(z)>=0 e a cota superior de p convergiria a p(z), contradição. A regra best-first refina todas as caixas que permanecem acima de tal limiar, pois há apenas finitas caixas até cada profundidade. A cota inferior por pontos racionais não necessariamente converge em variedades de dimensão menor: a densidade das amostras viáveis deve ser garantida separadamente. Quando o domínio é o fecho de seu interior (nas coordenadas ativas) e a subdivisão explora caixas de maior cota, a amostragem de pontos internos pode aproximar os máximos. Um limite de trabalho fixo não implica fechamento do gap.

## 4. Certificados algébricos de positividade

Sejam A = (G_1,...,G_m, theta_1,1-theta_1,...,theta_d,1-theta_d). Uma identidade racional

$$U-p=\sum_s w_s h_s^2\prod_{j\in F_s}A_j,\quad w_s\ge0,$$

prova `p<=U` em Theta, independentemente da subdivisão. O verificador checa a identidade coeficiente a coeficiente. Para probabilidades, verifica-se diretamente `p=sum ...` para provar p>=0. Os fatores são índices zero-based na lista A e podem se repetir; `square` é o polinômio h_s; `weight` é racional não negativo. O verificador de positividade não exige solver externo. Exemplo: em x+y<=1,

$$\frac14-xy=\frac14(x-y)^2+\frac14(1-x-y)(1+x+y).$$

A identidade prova o limite superior exato, atingido em x=y=1/2. A busca automática propõe combinações não negativas de um dicionário finito de produtos de até dois geradores e quadrados de formas lineares centradas na testemunha. Um LP numérico propõe coeficientes, que são racionalizados e aceitos apenas se a identidade for exata. Uma proposta que falha não altera a cota de Bernstein. Trata-se de uma classe limitada de certificados tipo preordenamento, NÃO de um solucionador SDP/SOS completo nem de uma afirmação de completude para polinômios não negativos. Certificados fornecidos explicitamente podem ser mais gerais que o dicionário automático.

## 5. Mestre finito e corte

Comece com a lista de sementes S, todas verificadamente admissíveis. Para cada J, construa um mestre em forma de sequência, com uma cópia oculta do estado físico por parâmetro testemunha. Uma mesma política é usada em todas as cópias. O certificado dual do mestre (incluindo multiplicadores de custo quando aplicável) dá D <= V_Theta; um certificado de inviabilidade do mestre prova inviabilidade robusta. O risco e custo de uma política mestre são avaliados em todo Theta com o oráculo global. Uma política dá U válido apenas quando TODAS as cotas superiores de custo esperado respeitam o orçamento. Uma violação testemunhada em parâmetro racional pode produzir um novo corte. Se a avaliação não certifica viabilidade e nenhum corte novo é encontrado, o estado permanece `unresolved`; isso não prova inviabilidade. O melhor U certificado é preservado. Fechamento D=U é ótimo global.

Para risco sem orçamento esperado, a compacidade do simplex de estratégias finitas (com recordação perfeita) e a continuidade uniforme dos riscos em theta asseguram que mestres sobre redes de pontos admissíveis cada vez mais densas aproximam o valor robusto. Mesmo sem densidade racional no domínio, existe a aproximação matemática por redes reais finitas. A implementação só usa testemunhas racionais certificadas, portanto não alega resolver conjuntos com pontos ótimos isolados irracionais. Restrições de orçamento no limite podem exigir folga ou certificados algébricos exatos adicionais. O algoritmo de cortes limitado não tem garantia de terminar com gap zero.

## 6. Leis cardinais e perdas contínuas

O teorema binomial adaptativo robusto da versão anterior permanece válido: o prior finito é indexado por cenário e parâmetro, e sua projeção para os cenários não aumenta os suportes. Para q planos determinísticos e ação de dimensão r, a cota multiplicativa com d0=q(r+1) não depende do número de pontos em Theta. Para perdas separáveis, d0=2q. Com custos esperados deve ser usada a correção de orçamento dual. O tipo `robust_cardinal_law` aceita o novo tipo de trabalho e verifica a pertinência das testemunhas antes das transferências.

As perdas suaves e L2 usam as rotinas prévias de discretização, tangentes ou vetores duais de cone e médias condicionais. A troca de ambiguidade não altera a cota uniforme de discretização, porque os decodificadores não alteram a estrutura da aquisição. O mestre usa tabelas racionais de perda e a avaliação global usa essas mesmas tabelas ou as tabelas da média terminal. A certificação de raio algébrico L2 sem aquisição continua disponível. Não se eleva a esperança de norma L2 ao quadrado.

## 7. Controles e limitações

- `interior-quartic`: p=x(1-x)y(1-y), máximo exato 1/16; os quatro vértices têm risco zero. O mestre inicial de semente zero tem ótimo zero. Com uma rodada o resultado é [0,1/16].
- `triangle-domain`: p=xy em x+y<=1, risco ótimo 1/4; certificado exato pela identidade de positividade. O limite de Bernstein antes da identidade é 1073/4096 com 96 subdivisões.
- `disconnected-domain`: quartic com (x-1/4)(x-3/4)>=0, máximo analítico 3/64, intervalo computacional [3/64,50337/1048576].
- `diagonal-equality`: duas desigualdades representam x=y; `curved-domain`: restrição polinomial não linear.
- `polynomial-weights`: mistura não multilinear com peso 4x(1-x)y; risco 1/4. `signed-mixing`: peso 2x e complemento 1-2x, domínio x<=1/2; risco 1/2. `squared-kernel`: p=(x-y)^2, com certificados de p>=0 e 1-p>=0; risco 1/2.
- `cost-infeasible`: custo obrigatório x(1-x) com orçamento 1/8, inviável. Com 1/4, factível. O risco não é confundido com custo.
- `smooth`: perda quadrática de Bernoulli no controle quartic, valor 15/256, estimativa 1/16. `l2`: norma absoluta escalar como caso L2, valor 1/16. `cardinal`: leis robustas sobre família polinomial.

Limites: 1 a 4 parâmetros, graus de kernel individuais 0 a 4, até 32 árvores de controle, 16 restrições e 16 sementes, tensor de até 4096 coeficientes, 1024 subdivisões por avaliação, 32 rodadas de corte. Cada mestre herda até 32 modelos, 128 estados agregados, 256 linhas cenário-modelo e limites de matrizes. Perfis completos até oito cenários, horizonte estrutural até seis. Há crescimento exponencial na dimensão; não há promessa de algoritmo polinomial geral. Domínios compactos normalizados, polinômios racionais e estrutura comum; kernels gerais transcendentes, KL acoplada exata, espaços de estados contínuos e horizonte infinito multidimensional não foram implementados. Para W1/TV acopladas em alfabetos finitos, restrições lineares podem ser representadas por variáveis auxiliares de transporte, dentro dos limites atuais. Não há interface automática para converter essas classes. Não se afirma prioridade bibliográfica. A prova e o código ainda precisam de revisão externa.

## 8. API e reprodução

```python
from mobs.multidimensional import multidimensional_robust
from mobs.multidimensional_benchmark import models
from mobs.verify import verify_job

r = verify_job(multidimensional_robust(**models()['triangle-domain']))
assert r['bounds'][0] == r['bounds'][1]
print(r['bounds'])  # [1/4, 1/4] em Fraction
```

Para perdas suaves/L2, forneça `ambiguity='multidimensional'` e `multi={'degrees': [...], 'constraints': [...], 'seeds': [...]}`; `multi` também aceita `parameter_weights` e `probability_proofs`. Para o verificador isolado de identidade, `mobs.polynomial_certificate.verify_upper(p,G,seeds,upper,terms)` recebe polinômios em dicionários de tuplas de expoentes e frações. `verify_nonnegative` checa a identidade diretamente.

```bash
python -m mobs run examples/multidimensional.json --out novo.json
python -S -m mobs.verify novo.json
python -m unittest discover -s tests -p test_multidimensional.py -v
```

O verificador reconstrói os mestres, as probabilidades polinomiais e todas as envoltórias globais e verifica cada identidade. Compartilha as rotinas racionais de contrato e avaliação com o gerador, mas não importa o LP numérico, NumPy ou SciPy. O manifesto SHA-256 comprova a integridade dos arquivos, não a veracidade das hipóteses de modelagem.
