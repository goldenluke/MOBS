# Aprendizagem não estacionária, rastreamento e regret dinâmico

MOBS Core 1.6.25. Extensão matemática sintética, independente de domínio.

## 1. Contrato temporal

Sejam estados físicos finitos X, ações A, observações O, e um catálogo finito de regimes i. Cada regime contém distribuição inicial mu_i, kernel conjunto M_{i,a}(x;o,y) e perda c_i(x,a) em [0,1]. Todas as cardinalidades e alfabetos são comuns. A natureza escolhe antes do início uma palavra i_0,...,i_{H-1}; sua identidade não é dada ao decisor. O estado não é reinicializado em mudanças: mu_{i_0} é utilizado apenas no início. Uma política pode aleatorizar privadamente e depende apenas das ações e observações já disponíveis. Caso a perda realizada deva ser observada, deve estar codificada na observação; não é dada implicitamente. O comparador conhece a palavra completa, não os estados ocultos, e possui as mesmas restrições de recursos. Este é regret contra um oráculo informado sobre a trajetória exógena inteira, não necessariamente contra um oráculo que conhece apenas o regime atual.

Defina a semimétrica

    d(i,j) = max(max_{a,x} TV(M_{i,a}(x;.), M_{j,a}(x;.)), max_{a,x}|c_i(x,a)-c_j(x,a)|).

A distribuição inicial não faz parte da semimétrica: não há uma nova distribuição inicial a cada transição. O conjunto de palavras admissíveis é definido por

    sum_{t=1}^{H-1} 1(i_t != i_{t-1}) <= S,
    sum_{t=1}^{H-1} d(i_t,i_{t-1}) <= V.

Duas etiquetas distintas podem possuir semidistância zero. Logo, orçamento de mudanças e orçamento de variação são restrições distintas. Ambas são monotônicas por inclusão de conjuntos. A enumeração prefixal nunca descarta uma extensão admissível, pois os incrementos são não negativos; se excede o limite de caminhos, falha explicitamente, em vez de produzir um certificado de cobertura falso.

Para uma palavra p, o comparador tem custo C_p = inf_pi J_p(pi) e o regret é R_p(pi)=J_p(pi)-C_p. A norma de custo máximo M_H=sum_{t<H} beta^t fornece R_p in [0,M_H]. O problema global é inf_pi max_p R_p(pi). O perfil cardinal ordena subfamílias de palavras, não tempos de mudança ou número de regimes. Aumentar S ou V não reduz o ótimo se os demais contratos forem mantidos; o comparador C_p é específico de p, não depende da família que o contém.

## 2. Teorema da redução por relógio

Defina o espaço aumentado X'={0,...,H-1} x X, distribuição inicial concentrada na camada 0 e kernel de transição

    M'_{p,a}((t,x);o,(min(t+1,H-1),y)) = M_{p_t,a}(x;o,y),
    c'_p((t,x),a)=c_{p_t}(x,a).

Entradas restantes são zero. O relógio é determinístico, portanto não revela o regime nem acrescenta observações. Por indução no comprimento do histórico, para qualquer política observável, a lei conjunta de histórico e estado físico coincide com a do modelo aumentado, com probabilidade um na camada temporal adequada. Isso preserva perdas acumuladas, viabilidade de orçamento rígido em todos os históricos e a classe de políticas. Vale igualmente para o comparador informado sobre p. Portanto os regrets e todos os perfis são preservados exatamente. O solucionador de catálogo 1.6.24 é aplicável, com a ressalva de seus limites de tamanho.

A recursão de Bayes com massas não normalizadas é a mesma da versão anterior, agora aplicada ao relógio aumentado. O mestre de geração de colunas fornece candidatos numéricos, e o verificador reconstrói o catálogo de palavras e os modelos aumentados, recalcula os oráculos e verifica os limites inferior e superior racionalmente. A comparação open-loop mantém o mesmo comparador adaptativo. A lei cardinal aditiva anterior vale porque se trata de um jogo de regret sobre uma classe comum de políticas com perdas limitadas. Não se postula lei multiplicativa para este problema.

## 3. Teorema da cobertura de trajetórias contínuas

Considere kernels, perdas e distribuição inicial multiafins em theta∈[0,1]^d, interpolados por 2^d vértices. Agora a natureza escolhe theta_0,...,theta_{H-1} com variação paramétrica sum ||theta_{t+1}-theta_t||_infty <= V. A variação paramétrica é distinta da semimétrica sobre kernels da seção 1. Use uma malha G de passo 1/g; o arredondamento ao ponto mais próximo satisfaz ||theta_t-q_t||_infty<=1/(2g). Logo

    sum ||q_{t+1}-q_t||_infty <= V+(H-1)/g.

A malha interna contém todas as palavras de G admissíveis sob V, portanto sua solução fornece um limite inferior. A malha externa contém todas as palavras de G sob min(H-1,V+(H-1)/g), portanto cobre a imagem arredondada de toda trajetória admissível. O orçamento externo NÃO é interpretado como evidência de uma trajetória verdadeira admissível; é usado somente para construir uma política robusta superior.

Por acoplamento da interpolação multiafim, para qualquer par theta,q arredondado a discrepância dos pesos dos vértices em TV é no máximo eta=1-(1-1/(2g))^d. Multiplicando pelos diâmetros dos vértices obtêm-se cotas delta_i (distribuição inicial), delta_k (kernel) e delta_c (perda). Acople as duas execuções da mesma política com aleatoriedade privada comum: até a primeira divergência dos pares observação/estado, ações iguais são usadas, e a probabilidade de divergência antes da etapa t é no máximo 1-(1-delta_i)(1-delta_k)^t. Por isso,

    |J_theta(pi)-J_q(pi)| <= B_H
    B_H = sum_{t<H} beta^t min(1, 1-(1-delta_i)(1-delta_k)^t+delta_c).

Como vale para toda política, |C_theta-C_q|<=B_H, daí |R_theta(pi)-R_q(pi)|<=2B_H. Se D_in é o limite inferior interno e U_out o limite superior externo certificado,

    D_in <= V_cont <= min(M_H,U_out+2B_H).

A prova é válida para parâmetros que mudam a cada tempo, mas não para natureza que adapta a escolha à aleatoriedade ou às observações durante a execução. Em horizonte fixo, a margem de acoplamento vai a zero com a malha. Pela compacidade do espaço de trajetórias, todo limite de palavras externas com passo tendendo a zero é admissível. O conjunto de árvores determinísticas de decisão é finito, e a perda é contínua na trajetória e na distribuição sobre árvores. Isso implica convergência do ótimo externo para o ótimo contínuo. A convergência da cota interna requer densidade de palavras internas; para a restrição de variação L∞, com V>0, contraia a palavra em torno de theta_0 por um fator ligeiramente menor que um para obter folga e arredonde; para V=0 arredonde uma palavra constante. Assim, se os mestres finitos fecharem seus gaps, ambas as cotas convergem. O limite de 64 palavras impede que essa garantia assintótica seja interpretada como escalabilidade irrestrita do código.

## 4. Teorema do filtro sequencial de trajetórias ocultas

Com uma palavra p fixa, a massa não normalizada após o histórico h_t é

    w_p(t+1)=w_p(t) M_{p_t,a_t,o_{t+1}}, L_p(t)=sum_x w_p(t)_x.

Para uma mistura de referência precomprometida q_p>0, defina Q_t=sum_p q_p L_p(t). Sob a verdadeira palavra p*, ações selecionadas por regra previsível comum aos modelos têm fatores de probabilidade cancelados na razão Q_t/L_{p*}(t). Essa razão é um supermartingale não negativo (pode perder massa no suporte nulo). Pela desigualdade maximal de Ville, P_{p*}(sup_t Q_t/L_{p*}(t)>1/alpha)<=alpha. Assim a região simultânea

    C_t={p: L_p(u)>=alpha Q_u para todo u<=t, L_p(t)>0}

contém p* com probabilidade ao menos 1-alpha, uniformemente nos tempos até H. Uma palavra eliminada nunca retorna, ainda que a razão de verossimilhança venha a melhorar. A confiança refere-se à palavra inteira especificada antes da coleta, não a uma sequência de adversários escolhidos a posteriori. O conjunto deve conter a verdade e a política de coleta não pode acessar informações privadas específicas do modelo.

O filtro retorna a posteriori da mistura completa (não truncada), o conjunto de confiança, as distribuições físicas condicionais por palavra, intervalos coordenados da distribuição física e da próxima observação por ação. Probabilidade posterior e confiança frequentista não são equivalentes. A previsão depende do regime da próxima etapa, que pode diferir do que gerou a última observação. Históricos impossíveis em toda a família são rejeitados; conjuntos de confiança vazios não são preenchidos artificialmente.

### Continuação condicional

Para cada palavra sobrevivente, preserve sua crença física w_p(t)/L_p(t) e o sufixo da palavra. Resolva o regret condicional futuro sobre esse catálogo, sem reinicialização. O novo comparador é ótimo para o sufixo condicionado ao histórico dado; a perda passada é excluída. O usuário fornece o orçamento restante; não se reivindica consistência dinâmica do minimax original, nem o regret de um oráculo que gerou outro histórico. A política superior é válida para a palavra verdadeira no evento de cobertura (condicionalmente ao histórico observado no sentido de avaliação de seu risco futuro, não uma nova garantia de cobertura condicional).

## 5. Teorema da estimação de linhas sob deriva e amostragem previsível

Em tempos j=0,...,t-1, no máximo uma linha R_j é selecionada de modo previsível, ou nenhuma observação é coletada. A variável categórica Y_j tem lei condicional P_{j,R_j} em K resultados. Admita limites preestabelecidos d_j∈[0,1] sobre max_r TV(P_{j+1,r},P_{j,r}); o alvo é a linha no tempo t, após o último incremento. A sequência de leis pode ser previsível e dependente da história, desde que esses limites sejam válidos. A seleção deve ocorrer antes de observar o resultado, não por descarte dependente do próprio resultado.

Fixe horizonte máximo N, número R de linhas e nível alpha. Para cada intervalo de calendário [a,b), linha e subconjunto de resultados, os incrementos centrados I(R_j=r)(I(Y_j∈E)-P_{j,r}(E)) têm mgf condicional limitado por exp(lambda² I(R_j=r)/8). Logo, no evento de n visitas, a probabilidade de soma centrada maior que sqrt(n L/2) é limitada por exp(-L), usando lambda=4 sqrt(n L/2)/n e o supermartingale exponencial. Unindo todos os intervalos, contagens de visitas, linhas e subconjuntos (no máximo R N³ 2^K escolhas), pode-se tomar

    L=ceil(log2(R N³ 2^K/alpha)),
    rho(n)=min(1, sqrt(L/(2n))).

A base 2 é uma escolha conservadora pois log2(x)>=ln(x) para x>=1; a raiz é arredondada para cima em aritmética racional. Com probabilidade >=1-alpha, simultaneamente para todos os intervalos, a TV entre a frequência e a média das leis das visitas é <=rho(n). A identidade TV=max_E(P(E)-Q(E)) elimina a necessidade de somar erros coordenada a coordenada.

Por desigualdade triangular e convexidade da TV, para qualquer janela W de visitas na linha r, o raio em torno da frequência que cobre a lei atual é

    B(W)=min(1, rho(|W|) + (1/|W|) sum_{j∈W} min(1,sum_{k=j}^{t-1}d_k)).

Todas as janelas sufixais de visitas são avaliadas e escolhe-se aquela com menor B. Essa escolha dependente dos dados é permitida pela cobertura simultânea. Sem visitas, ou sem qualquer informação de deriva, o raio 1 é uma resposta legítima. O método não estima automaticamente o orçamento de deriva nem garante consistência para uma deriva arbitrária. Se a deriva declarada for falsa, a garantia do raio atual não se aplica.

### Teste de mudança

Sob a hipótese nula de linha estacionária, quaisquer duas janelas disjuntas têm a mesma média condicional. Se as frequências diferirem por TV maior que a soma de seus raios de amostragem, a hipótese nula é rejeitada. O algoritmo examina janelas adjacentes com extremidade no prefixo atual, registrando o maior excesso positivo. Como a cobertura é simultânea em todo o horizonte declarado, a probabilidade de qualquer alarme sob estacionariedade de todas as linhas é <=alpha. Isso não certifica o instante exato de mudança, não distingue toda forma de deriva lenta e não fornece um atraso uniforme sem condições adicionais. O alarme não depende da veracidade da hipótese de deriva declarada; a hipótese nula é testada separadamente.

## 6. Teorema exato de rastreamento com feedback perfeito

Há m>=2 modos, perda 0 se a previsão coincide com o modo atual, 1 caso contrário. O modo é revelado somente depois da previsão, não antes; ações não alteram o modo. A palavra possui no máximo S mudanças não anunciadas. Defina q=(m-1)/m. Para r etapas restantes e s mudanças restantes, após conhecer o último modo, defina F(r,s). Então

    F(r,s)=E[min(s,Bin(r,q))],
    V(H,S,m)=q+F(H-1,S).

Prova inferior: use um prior exógeno sobre palavras: modo inicial uniforme; enquanto restar orçamento de mudança, escolha o próximo modo uniformemente e independentemente; quando o orçamento for esgotado, repita o último modo. A primeira previsão erra com probabilidade q, e cada etapa ativa tem a mesma probabilidade de erro, independente da estratégia. O número de mudanças acumulado é distribuído como min(s,Bin(r,q)). A esperança do número de mudanças é q vezes a esperança de etapas ativas. Logo esse prior prova a cota inferior.

Prova superior: F(r,0)=0, F(0,s)=0. Para r,s positivos, escreva A=F(r-1,s), B=F(r-1,s-1). Temos 0<=A-B<=1. Escolha prever uma mudança com probabilidade p=q(1+B-A), uniformemente entre os m-1 modos alternativos; caso contrário, repita o último modo. O custo no ramo sem mudança é p+A; no ramo com mudança é 1-p/(m-1)+B. Ambos são iguais a (1-q)A+q(B+1)=F(r,s), pela recursão binomial. A estratégia é viável e garante o valor para toda palavra admissível. A primeira ação uniforme completa a prova. O verificador calcula F por soma binomial inteira e disponibiliza a probabilidade p; não enumera as m^H palavras. A interpretação em regret é exata pois o oráculo conhecedor da trajetória tem perda zero.

Consequências: S=0 dá q, S>=H-1 dá Hq, e para S fixo com H→∞, V→q+S. Em particular, V<=q+S; a taxa média tende a zero se S=o(H). Para S proporcional a H com razão positiva, o regret é linear. A prova aplica-se somente a feedback perfeito posterior à decisão e perda de classificação, não a bandits gerais com feedback ruidoso nem a POMDPs arbitrários. A ausência de feedback, com regimes estáticos opostos, já pode causar regret linear, como demonstrado na versão anterior.

## 7. Teorema de composição em blocos independentes anunciados

Para blocos de comprimentos L_1,...,L_b, sem orçamento global compartilhado, reinicializações conhecidas e família produto de instâncias de bandits simétricos da 1.6.24 (signo e, se contínuo, magnitude escolhidos independentemente para cada bloco), o regret minimax acumulado satisfaz V_total=sum_j V_{L_j}. A política que reinicia o estimador por bloco demonstra a cota superior. Para a inferior, use priors produto aproximadamente menos favoráveis: condicionar ao histórico de blocos anteriores não altera a distribuição do modelo atual, e o custo Bayes por bloco é pelo menos sua cota inferior. Tome o limite dos priors aproximantes; no caso simétrico contínuo basta selecionar uma magnitude adversarial por bloco e prior uniforme no signo. A igualdade vale mesmo se a política usar todo o histórico, mas não quando os modelos dos blocos têm dependências informativas ou os limites de blocos são ocultos.

Aplicando as cotas anteriores para a família simétrica contínua, obtém-se

    sum_j L_j/(8 ceil(sqrt(L_j))) <= V_total <= sum_j min(L_j/2,ceil(sqrt(L_j))+1).

Portanto V_total=Theta(sum_j sqrt(L_j)) para essa classe. Para blocos aproximadamente iguais, Theta(sqrt(b H)); com um regime novo por decisão, a perda pode ser linear. A interpretação não é uma taxa universal de bandits com orçamento de variação, nem resolve detecção ótima de mudanças. A literatura clássica investiga outras taxas para classes distintas: Besbes, Gur e Zeevi, *Stochastic Multi-Armed-Bandit Problem with Non-stationary Rewards*, NeurIPS 2014 (https://arxiv.org/abs/1405.3316), e *Non-Stationary Stochastic Optimization*, Operations Research 63(5), 2015 (https://doi.org/10.1287/opre.2015.1408). Estes resultados clássicos não são reivindicados como novos.

## 8. API, auditoria e controles

- `nonstationary_regret`: catálogo de regimes, horizonte, `max_switches`, `variation`, `discount`, `action_costs`, `budget`, `profile`, `compare_open_loop`. A natureza escolhe a palavra completa antes de jogar; a enumeração é exata.
- `continuous_drift_regret`: vértices multiafins, dimensão, malha, horizonte, variação paramétrica L∞, orçamento e desconto. Dois mestres com cobertura interna/externa e cota de acoplamento.
- `nonstationary_filter`: mesma família discreta, histórico de pares ação-observação, prior positivo fixado antes dos dados e alpha. Distribuições posteriores e região simultânea.
- `nonstationary_replan`: recebe trabalho de filtro válido e orçamento residual; preserva crenças por palavra e resolve regret futuro condicional.
- `drift_windows`: número de linhas e resultados, `max_steps`, log de pares inteiros linha/resultado (ou None), lista de incrementos de deriva de comprimento max_steps e alpha. A estimativa é da linha no tempo len(log). O alvo é o próximo tempo; a última transição de lei também entra no viés. Usar o mesmo max_steps e alpha para todos os prefixos.
- `perfect_tracking`: horizonte, orçamento de mudanças, número de modos, retorno exato e regra para a próxima previsão.
- `nonstationary_blocks`: comprimentos de blocos conhecidos, modos fixed (magnitude fixa), continuous (intervalos de Bernstein), rate (cotas analíticas), sem desconto.

```python
from mobs.nonstationary import nonstationary_regret, nonstationary_filter, nonstationary_replan, perfect_tracking, drift_windows
from mobs.nonstationary_benchmark import mode_catalog
from mobs.verify import verify_job
M=mode_catalog()
print(verify_job(nonstationary_regret(M,3,max_switches=1))['bounds']) # 5/4
f=nonstationary_filter(M,3,[['0','0']],max_switches=1)
print(verify_job(f)['next_modes']) # [0,1]
print(verify_job(nonstationary_replan(f))['bounds']) # 3/4
print(verify_job(perfect_tracking(1000,10))['bounds']) # exato, próximo de 10,5
w=drift_windows(1,2,200,[[0,0]]*100+[[0,1]]*100,[0]*99+[1]+[0]*100)
print(verify_job(w)['rows'][0])
```

A verificação usa apenas a biblioteca padrão e aritmética racional, reconstruindo a enumeração, os modelos, as razões de verossimilhança, as janelas e as fórmulas. Compartilha contratos com o construtor; não constitui uma formalização em assistente de provas. Candidatos de LP do solucionador herdado não são provas. Certificados de filtragem exata significam cálculo exato, não certeza estatística. Cotas de confiança não são contabilizadas como igualdades de um ótimo. Contagens agregadas incluem certificados aninhados e não representam experimentos independentes.

## 9. Limites

Catálogo de até 16 regimes, horizonte 12, 64 palavras exatas (perfis completos até oito), 12 estados após aumento temporal e limites de 2.048 entradas e trabalho de Bellman herdados; por isso a solução geral é para instâncias pequenas. A inferência por catálogo não requer construir o relógio aumentado, mas preserva os limites de palavras e horizonte. Família contínua de até três parâmetros com no máximo 64 palavras externas; ausência de truncamento silencioso. Janelas: até 32 linhas e 32 resultados, 512 etapas, seleção previsível; não aplicável diretamente a estados ocultos não rotulados. Rastreamento perfeito: até 2.048 etapas, oito modos, cálculo inteiro, sem enumerar árvores. Blocos: até 128, magnitude fixa até horizonte 256 por bloco, contínua até 64, cotas de taxa até 10^12. Não há estimação universal de POMDPs não estacionários irrestritos, detecção ótima sem hipóteses, identificação de mudanças observacionalmente invisíveis, minimax para natureza adaptativa endógena, regret de alta probabilidade geral ou certificação formal em Lean. Não se afirma prioridade bibliográfica. Revisão externa pendente.
