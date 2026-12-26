# MOBS 1.6.10 — Horizonte infinito robusto

## 1. Contrato

Estados ocultos finitos, ações e observações finitas, custos não negativos conhecidos e homogêneos. A estimativa escalar d e a aquisição a são escolhidas antes da transição do instante t. O kernel conjunto M_a,o(x,y) produz o próximo estado e a próxima observação. As perdas são |d-g_x|/s_x + gamma*c(a), s_x>0. O objetivo é minimizar, sobre políticas com memória arbitrária e aleatorização privada, o máximo sobre cenários iniciais e modelos admissíveis da esperança de soma de perdas beta^t, 0<=beta<1. A estimação não altera o processo nem é uma observação. Restringir a estimativa a uma mistura dos alvos é suficiente para a perda absoluta: truncamento no intervalo dos alvos e interpolação nos intervalos entre alvos adjacentes preservam ou melhoram a perda de cada estado.

Regimes implementados:

* `fixed`: catálogo finito de modelos homogêneos persistentes, não observados.
* `rectangular`: cada linha conjunta (a,x) pode ser escolhida no envoltório convexo das linhas do catálogo, independentemente ao longo das trajetórias, condicionada ao histórico, ação e estado oculto.
* `tv`: a mesma estrutura retangular, com bolas TV no simplex conjunto (o,y), inclusive coordenadas nominalmente nulas; um raio por estado de origem. Testemunhas adicionais homogêneas devem estar dentro das bolas, linha a linha.
* `segment`: M(theta)=(1-theta)M0+theta M1, theta fixo e desconhecido em [0,1]. Não se permite escolher theta independentemente por tempo, estado ou ação.

Os modelos compartilham estados, estrutura de ações/resultados, custos, alvos, escalas e distribuições iniciais. Para os modos retangulares, o limite superior permite que a natureza veja também o índice e a memória do controlador selecionado na cauda. Isso define uma relaxação pessimista se a aleatorização de cauda for privada. A avaliação é exata para cada controlador fixado quando o certificado Bellman é uma igualdade, sob o adversário que conhece seu estado de memória. O limite inferior cobre a classe inteira de políticas (inclusive privadas), logo a igualdade D=U prova o ótimo mesmo para a classe menos pessimista. Não se afirma igualdade do valor da política aleatorizada em cauda sob adversário menos informado, salvo demonstração adicional.

## 2. Prefixo e controladores infinitos

A política implementada usa uma árvore completa de H aquisições explícitas (H>=1). Nas folhas seleciona uma máquina determinística finita. Uma máquina tem memória j, ação a(j), estimativa d(j) e atualização u(j,o). Seu espaço produto é (x,j). Incluem-se automaticamente controladores constantes nos alvos e no ponto médio dos alvos extremos, além das máquinas fornecidas pelo usuário. O limite superior é relativo a esse catálogo de máquinas; não se declara otimização de todas as máquinas finitas possíveis.

Para modelo persistente B, a avaliação exata da máquina é v=(I-beta P)^(-1)r. Para a classe retangular, defina

T(v)(x,j)=r(x,j)+beta max_{p in U_{a(j),x}} sum_{o,y} p(o,y) v(y,u(j,o)).

T é monótono e contração sup com módulo beta. Possui um único ponto fixo, igual ao pior valor descontado (otimalidade por programação dinâmica, limite uniforme dos valores finitos). Se v>=T(v), então v domina esse ponto fixo. O algoritmo escolhe linhas maximizadoras e resolve sistemas lineares racionais. Em caso de limite de iterações, usa o resíduo positivo e/(1-beta) para converter o candidato em super-solução. O vetor constante M/(1-beta), onde M limita a perda por etapa, também é super-solução; o mínimo componente a componente de duas super-soluções continua sendo super-solução por monotonicidade. O verificador checa cada desigualdade racional. Em caso de igualdade em todas as entradas, certifica o valor exato da máquina. Não depende da convergência numérica do LP.

No prefixo, a avaliação adversarial retrospectiva para política comportamental fixa é

W_h(x)=sum_{a,d} pi_h(a,d)[ell_x(d)+gamma*c(a)+beta max_p sum_{o,y}p(o,y)W_{h,a,o}(y)].

Na folha, usa-se a média dos valores dos controladores escolhidos, autorizando o adversário a conhecer a escolha. Para modelos persistentes, avaliam-se as mesmas políticas separadamente em cada modelo, sem maximizar linhas entre etapas.

## 3. Otimização convexa do prefixo

Pesos de realização y_{h,a,d} são não negativos e conservam a massa: a soma na raiz é 1 e a soma em cada filho (h,a,o) é sum_d y_{h,a,d}. As escolhas de estimativa não alteram transições. Para um catálogo persistente, os riscos por modelo e distribuição inicial são lineares nesses pesos, inclusive as caudas exatas. O LP minimiza a maior perda entre modelos amostrados. O problema retangular usa variáveis W_h(x) ponderadas pelo peso de realização, z_{h,a,x} e epígrafos para o máximo por linha. Impõe-se W_h(x)>=sum_{a,d}y_{h,a,d}r(x,a,d)+beta sum_a z_{h,a,x}. Para cada linha p admissível, z>=p·W_filhos. Na folha W_h>=sum_c y_{h,c} v_c. A distribuição inicial aplicada à raiz fornece uma restrição linear de risco. Por indução, os epígrafos representam o pior valor para cada política e cada estado, sob a visibilidade de cauda explicitada acima.

No caso TV, o máximo é representado por transporte de massa: um plano de transporte tem marginais de origem p e custo 1 por massa transportada fora da diagonal; custo mínimo de transformar p em q é TV(p,q). A dualidade do LP de transporte dá

max_{TV(p,q)<=rho} q·v = min_{t>=0,u_i>=v_j-t*1(i!=j)} [rho*t+sum_i p_i*u_i].

Como as variáveis de valor são não negativas, u_i>=0 não restringe o ótimo. O verificador usa uma fórmula independente da formulação LP: transfere até rho de massa dos menores valores para o maior valor; retirar massa de coordenada com valor máximo não aumenta o objetivo. Isso equivale à cota sum_i z_i(max(v)-v_i), 0<=z_i<=p_i, sum z_i<=rho. A massa retirada de coordenadas estritamente inferiores cabe nas coordenadas máximas. A avaliação racional de política verifica a validade do limite superior mesmo se a reconstrução racional da solução numérica não for ótima.

## 4. Limite inferior sobre todas as políticas

Qualquer família finita G de modelos admissíveis (persistentes) fornece uma relaxação. Em `rectangular`, inclui-se também a média do catálogo, válida no envoltório de cada linha. Em `tv`, o usuário pode fornecer testemunhas adicionais admissíveis. Em `segment`, G é a malha uniforme. Um prior lambda sobre pares (modelo, cenário inicial) é um certificado dual. As massas não normalizadas w_B(h) propagam-se pelo kernel de seu modelo, com observações comuns; o decisor não conhece o modelo. Recursão de Bayes truncada:

F_H=0; F_h(w)=min_d sum_B w_B·ell(d) + min_a [gamma*c(a)*sum_B |w_B| + beta sum_o F_{h,a,o}((w_B M^B_{a,o})_B)].

Sua raiz D0 é um limite inferior sobre qualquer política infinita. Uma cota adicional de perda por etapa para cada modelo B é

f_B = min_{a,x} sum_o min_d sum_y M^B_{a,o}(x,y)ell_y(d) + gamma min_a c(a).

Mesmo concedendo o estado anterior e o modelo ao decisor, não é possível superar o primeiro termo em média em etapas t>=1. Assim, a cauda a partir de H>=1 é limitada inferiormente por beta^H/(1-beta) vezes a média de f_B sob lambda. Para testemunhas estáticas sem informação (M^B_{a,o}=p^B_{a,o} I), a posteriori do estado não se modifica depois do prefixo, mesmo com ações adaptativas. Revelando o modelo na folha, acrescenta-se à condição terminal a perda mínima de Bayes nesse modelo dividida por (1-beta); o custo mínimo já está na cota f_B. O limite reforçado é a nova recursão mais a cota da cauda de f_B. Não há dupla contagem: f_B para esses modelos tem perda de recuperação zero e apenas custo. O verificador refaz as recursões exatamente, sem o LP, checando o prior. O prior pode ser obtido do LP truncado ou escolhido entre priors uniformes de testemunhas individuais. Nenhum desses procedimentos precisa encontrar um prior global ótimo para que D seja válido.

## 5. Garantia contínua em horizonte infinito

Se dois modelos têm distância TV máxima por linha delta, acoplam-se os estados e observações, usando a mesma aleatorização de política até a divergência. No instante t, antes da transição, a chance de divergência não excede 1-(1-delta)^t. Para perdas por etapa em [0,M],

|R(pi,B)-R(pi,B')| <= M sum_{t>=0} beta^t [1-(1-delta)^t]
= M*beta*delta / ((1-beta)*(1-beta+beta*delta)).

No segmento, a malha j/grid tem distância de parâmetro ao ponto mais próximo <=1/(2*grid). Logo delta <= rho_end/(2*grid), onde rho_end é a maior TV entre linhas dos extremos. Avaliando a política infinita exatamente em cada nó da malha, e adicionando a cota acima ao maior risco amostrado de cada cenário, obtém-se um limite superior para todos os parâmetros reais. Pode ser limitado por M/(1-beta). Não é necessário supor que o máximo de uma função racional de theta ocorra nos extremos. O limite D da malha é válido para o contínuo. A margem de continuidade converge a zero com o refinamento da malha; isso não garante que o gap total feche, pois a família de controladores e a cota de Bayes também podem limitar a precisão.

## 6. Controles analíticos

**Observação ruidosa TV.** Estado binário, renovação uniforme em cada transição, observação nominal do estado novo, raio epsilon<=1/2. Estimar pelo último resultado custa no máximo epsilon por etapa t>=1, e 1/2 na primeira. A testemunha homogênea de canal simétrico com erro epsilon (transição uniforme, observação possivelmente errada) pertence à bola e garante perda irredutível epsilon por etapa, inclusive com o estado anterior revelado. Logo V=1/2+beta*epsilon/(1-beta). Para beta=3/4, epsilon=1/4, V=5/4. Sem essa testemunha, o controle gera [1/2,5/4], embora o ótimo analítico seja conhecido.

**Persistência versus retangularização.** Estado x fixo binário, modelo b fixo binário. Ações gratuitas calibrate, que revela b, e read, que revela x xor b. Sob prior uniforme independente de x,b, nenhuma primeira observação informa x; as etapas 0 e 1 custam 1/2. Após as duas ações, o estado é conhecido para sempre. Assim V_fixed=(1+beta)/2. A classe retangular contém o modelo médio, com ambas observações moedas independentes do estado; sob prior uniforme isso custa 1/2 em cada etapa. A estimativa constante 1/2 é factível, portanto V_rect=1/[2(1-beta)]. Para beta=3/4: 7/8 versus 2. O segmento também contém esse modelo médio, de modo que o valor analítico é 1/[2(1-beta)]; a certificação via malha genérica mantém o intervalo não fechado, conservadoramente, em vez de registrar o valor analítico como resultado do algoritmo. Para beta=1/2, grids 2,8,32: [1,7/5], [1,19/17], [1,67/65].

## 7. Uso e limites

```
from mobs.robust_infinite import robust_infinite
from mobs.robust_infinite_benchmark import noisy_reveal
from mobs.infinite_benchmark import reveal_after,memory
from fractions import Fraction as Q
from mobs.verify import verify_job
R=[[Q(1,2)]*2 for _ in range(2)]
j=robust_infinite([reveal_after(R)],[0,1],discount='3/4',horizon=1,
    ambiguity='tv',radius='1/4',controllers=memory(),witnesses=[noisy_reveal(Q(1,4))])
print(verify_job(j)['bounds']) # [5/4, 5/4]
```

`models` é uma lista de dicionários de ações homogêneas no formato de `infinite`. `grid` é o número de intervalos no segmento (1..32); `witnesses` são modelos homogêneos adicionais para TV (até 16). Limites herdados: 8 estados, 30 cenários, 8 ações e 8 observações por ação, H até 24, árvore até 3000 nós, até 32 controladores personalizados e 8 memórias por máquina, produto até 48. Catálogo até 16 modelos; 30 mil escolhas de prefixo, 2 milhões de células agregadas modelo/cenário/escolha, 2000 estados-produto acumulados. Limites adicionais do LP de 250 mil variáveis e 2 milhões de restrições. Não há garantia de tempo polinomial no horizonte, nem de fechamento de gap para catálogo arbitrário. O modo infinito ainda não incorpora perda vetorial, custo esperado isolado robusto, restrições de chance, perfis cardinais robustos, processos não homogêneos, ambiguidade semialgébrica geral ou custo médio sem desconto. Sem formalização Lean e sem reprodução externa. As técnicas de contração de Bellman, dualidade de transporte e acoplamento são clássicas; não se estabelece prioridade bibliográfica.
