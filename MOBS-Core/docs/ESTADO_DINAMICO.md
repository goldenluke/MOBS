# MOBS 1.6.1 — Estado oculto variável no tempo

## Contrato

Seja X um conjunto finito de n estados ocultos, h um histórico de ações e resultados observáveis, a uma aquisição admissível, e o um resultado. A árvore especifica matrizes racionais não negativas M(h,a,o) de dimensão n×n, com soma sobre (o,x') igual a 1 para cada estado de origem x. Cada entrada representa P(X_{t+1}=x', O_{t+1}=o | X_t=x, h, a). Esta convenção é conjunta: observar antes ou depois da transição é uma escolha do modelo, não uma independência imposta. A transição pode depender da ação e do histórico. É uma hipótese de suficiência do estado corrente e do histórico observável; dependências latentes adicionais exigem aumento do estado.

O conjunto finito de cenários iniciais é dado por distribuições I_i sobre X (por padrão, todos os estados pontuais). O alvo g(x) e a escala s(x)>0 referem-se ao estado no instante da parada. Alvos dependentes do tempo, ou alvos do estado inicial, podem ser modelados por aumento do espaço oculto (tempo, estado inicial, estado corrente), dentro dos limites dimensionais; não há API especializada para isso. O decisor não observa X diretamente. As ações têm custo c(h,a)>=0. A política usa apenas h e aleatorização privada. A parada só é permitida onde `stop=true`. Todo caminho estrutural, inclusive de probabilidade zero, deve respeitar o orçamento B. O horizonte é finito.

Objetivo: minimizar sobre políticas admissíveis o máximo, entre cenários iniciais i, de E_i[ |d-g(X_tau)|/s(X_tau) + gamma * C ], com gamma>=0. C é custo acumulado e tau o instante de parada. A restrição orçamentária é por trajetória e não apenas em esperança. Os custos e perdas são racionais. A escolha de parar antes pode alterar o instante do alvo: não é equivalente a prever um alvo em horizonte fixo; para esse caso, deve-se impedir parada antecipada. Ações que modificam o alvo (controle) são distintas de aquisição puramente observacional.

## Proposição 1: forma de sequência

Para cada cenário inicial i, propague a linha q_i(h) de massas de estados, começando em I_i. Para filho h'=(h,a,o), q_i(h')=q_i(h)M(h,a,o). Estas massas excluem as probabilidades de decisão. Seja y(h,a) o peso de realização de uma aquisição e z(h,d) o de parar com estimativa d. Na raiz, a soma de pesos é 1; nos filhos de (h,a), a soma é y(h,a), separadamente para cada resultado. Todos os pesos são não negativos. Essas equações são equivalentes a políticas comportamentais por normalização; pesos zero admitem escolha arbitrária local. Para a perda absoluta, basta considerar d no conjunto finito dos alvos: qualquer ação entre dois alvos adjacentes é representável por mistura dos extremos com a mesma perda em todos os estados, e truncar fora da faixa não piora. A perda por cenário é linear:

L_i = sum_h [sum_d z(h,d) sum_x q_i(h,x)|d-g(x)|/s(x) + gamma sum_a y(h,a)c(h,a)sum_x q_i(h,x)].

Portanto minimizar t com L_i<=t e as equações de fluxo é um LP finito que otimiza globalmente a classe declarada, não um catálogo de políticas. A poda recursiva exclui ações que excedam o orçamento ou tenham algum filho estrutural sem política factível; por indução, a poda é exata para essa convenção. Uma raiz vazia certifica inviabilidade sem LP.

## Proposição 2: certificado de Bellman

Para um prior lambda sobre os cenários iniciais, defina w(raiz)=sum_i lambda_i I_i. O peso não normalizado depois de uma observação é w'=w M. A recursão de Bayes é

F(h,w)=min{ min_d sum_x w_x |d-g(x)|/s(x), min_a [gamma c(h,a) sum_x w_x + sum_o F((h,a,o),w M(h,a,o))] },

com opções de parada ou aquisição somente quando legais. Não se divide por massas zero. Prova: a perda de Bayes de parar é o primeiro termo; continuar soma custos e valores dos filhos, cujas decisões podem ser otimizadas independentemente. A indução no horizonte prova a identidade, inclusive em ramos de massa zero. Como a média ponderada é menor ou igual ao máximo, D=F(raiz,w)<=V. Para a política proposta, o verificador calcula para cada estado corrente as perdas e custos esperados de trás para frente, usando as matrizes M. Na raiz mistura pelas linhas de I e toma U=max_i(L_i). Logo D<=V<=U. Igualdade racional prova ótimo global. A existência de dualidade sem gap decorre do LP finito ou de minimax sobre o politopo compacto de estratégias em forma de sequência e o simplex dos cenários. A reconstrução racional numérica pode não fechar o intervalo; o verificador não usa tolerância para declarar igualdade.

## Proposição 3: redução estática

Substitua cada probabilidade p_i(o|h,a) do tipo `adaptive` por M_{xx'}=p_x(o|h,a)1{x=x'}. Para I identidade, o estado jamais muda, a perda terminal é a perda original e as equações de fluxo e Bayes coincidem. Assim os valores são idênticos para todos os orçamentos e penalizações legais. Dois controles independentes testam essa redução.

## Proposição 4: comparação não adaptativa

Uma sequência fixa é escolhida antes de observar, inclusive por aleatorização. A mesma sequência de nomes deve ser legal em todos os ramos estruturais, com parada no final; o decodificador terminal ainda observa toda a trajetória. Enumeram-se as sequências comuns e constrói-se uma árvore auxiliar com escolha inicial gratuita (transição identidade). O espaço de estratégias fixas está contido nas adaptativas. Se ambos os valores têm intervalos [Da,Ua] e [Df,Uf], o prêmio pertence a [max(0,Df-Ua), Uf-Da]. Se nenhuma sequência comum existe, a comparação é inviável e o prêmio numérico não é definido. O verificador reenumera a cobertura.

## Controles analíticos

- Transição binária que troca o estado com probabilidade e em [0,1/2]. Se uma única aquisição obrigatória observa o estado anterior à transição, o risco terminal ótimo é e: o estimador que retorna o estado observado tem risco e em cada cenário; sob prior uniforme, o estado final condicionado tem probabilidade de troca e, provando a cota inferior. Se a observação revela o estado posterior, o risco é zero. Os dois modelos têm a mesma matriz de transição marginal.
- Revelação perfeita seguida obrigatoriamente de uma transição que torna o estado equiprovável, sem nova observação: risco final 1/2, mesmo tendo conhecido perfeitamente o estado anterior. Se a parada é permitida antes da transição, risco zero. Isso não contradiz a monotonicidade por orçamento para uma árvore fixa: aumentar o orçamento expande políticas, enquanto alterar o instante obrigatório modifica o problema.
- Estado inicial conhecido com troca de probabilidade 1/4 e nenhuma observação: risco final 1/4 quando a transição é obrigatória, zero quando a parada inicial é admissível.
- Construção de quatro estados e dois contextos, com troca determinística do bit alvo a cada aquisição. O contexto é observado primeiro; A distingue o alvo em um contexto e B no outro. A reversão determinística é conhecida e o alvo depois de duas aquisições coincide com o inicial. Política adaptativa de risco zero, sequência fixa aleatorizada de risco 1/4. O limite inferior fixo decorre do prior uniforme: qualquer sequência de dois experimentos deixa ao menos um par de estados de alvos opostos indistinguíveis; uma mistura simétrica das duas sequências probe+A e probe+B atinge 1/4. A penalização 1/16 produz valores certificados 1/8 e 3/8.
- Controle de ação que redefine todos os estados a zero, sem observar. Com gamma=1/8 e custo unitário, o valor é 1/8, risco terminal zero. É controle do estado, não recuperação de informação sobre o estado anterior. Não comparar esses objetivos sem fixar a semântica do alvo.
- Duas distribuições iniciais não pontuais (3/4,1/4) e (2/3,1/3), sem aquisição, têm ótimo 1/3.
- Controles de inviabilidade: orçamento insuficiente; árvore com uma ação posterior obrigatória diferente em cada ramo, permitindo política adaptativa, mas nenhuma sequência comum.

## Execução e auditoria

17 novos trabalhos, dos quais 16 têm ótimo adaptativo exato, 15 têm ótimo de sequência fixa exato, 1 tem inviabilidade adaptativa e 1 tem inviabilidade apenas na comparação fixa. São 31 novos certificados D=U; inviabilidades estruturais são verificadas separadamente e não contadas como igualdades. 18 testes novos, incluindo enumeração direta de vetores de perdas de políticas puras, redução estática, rejeição de adulterações e certificado intervalar deliberado. Total da referência: 112 trabalhos, 1696 certificados internos exatos; 150 testes passaram. Os 95 trabalhos anteriores e relatórios foram regenerados com igualdade dos objetos JSON.

`dynamic_contract.py` valida e poda; `dynamic.py` propõe LP esparso; `verify_dynamic.py` usa apenas biblioteca padrão e não importa o solucionador; `dynamic_benchmark.py` fornece controles. Limites: 12 estados, 30 cenários iniciais, profundidade 6, 2000 nós de entrada, 200000 células de matrizes, 128 sequências fixas e 20000 nós expandidos. O custo da árvore cresce exponencialmente no horizonte. Não há inferência de transições, incerteza robusta de transições, horizonte infinito, restrição exclusiva de custo esperado, política em espaço contínuo, integração vetorial ou formalização Lean. Não foi demonstrada novidade bibliográfica ou reprodução externa. Técnicas clássicas de decisão sequencial, LP e Bellman são usadas; a contribuição aqui é sua integração certificada ao núcleo.
