# Iteração 06 — Aquisição adaptativa certificada

## 1. Modelo

Estado oculto fixo i em {1,...,n}, alvo g_i racional e escala s_i>0. Cada histórico observável h é um nó de árvore finita, com ações de aquisição A(h), custo racional não negativo c(h,a) e probabilidades condicionais p_i(o|h,a), somando 1 para cada i. Parar pode ser permitido ou proibido. A política conhece h e não conhece i. A dependência entre observações é expressa pelo kernel em cada histórico; não se exige iid. O custo total C é a soma dos custos das aquisições. O orçamento B deve valer em toda trajetória estrutural, mesmo se ela tem probabilidade zero em todos os estados. Poda-se recursivamente cada ação de custo maior que o orçamento restante ou cujo algum filho não admita continuação factível. Se parar não for permitido e nenhuma ação sobrar, o nó é inviável. A API rejeita ausência de política factível, em vez de publicar certificado de inviabilidade.

O objetivo é V_B(gamma)=min_pi max_i E_i[|a_terminal-g_i|/s_i + gamma C], gamma>=0, sob C<=B por trajetória. Uma política comportamental escolhe uma distribuição sobre parar com estimativa t ou adquirir a, em cada histórico. É suficiente usar t entre os alvos distintos: projetar ao intervalo dos alvos não aumenta perdas; em cada intervalo entre alvos adjacentes, o vetor de perdas absolutas é afim. Uma mistura dos extremos reproduz o vetor; a média da mistura também não aumenta perda. Assim a discretização terminal não restringe o ótimo sobre estimativas reais. A aleatorização de aquisições é genuína.

## 2. Forma de sequência

Seja l_i(h) o produto das probabilidades condicionais de observação ao longo do histórico (sem probabilidades de decisão). Introduza pesos de realização z_(h,t) para parada e y_(h,a) para aquisição. Na raiz, a soma de z e y é 1. Em cada filho de (h,a), a soma é y_(h,a); o peso não inclui o kernel de observação. Todos os pesos são não negativos. Uma política local é recuperada dividindo os pesos pela soma; em histórico com soma zero, qualquer distribuição legal é suficiente. Reciprocamente os produtos de probabilidades de decisão de qualquer política fornecem pesos factíveis. Isso prova a equivalência da representação.

A perda por estado é linear:

L_i = sum_h l_i(h) [sum_t z_(h,t)|t-g_i|/s_i + gamma sum_a y_(h,a)c(h,a)].

O LP minimiza U sujeito a L_i<=U. O conjunto de pesos é um politopo compacto não vazio quando existe uma política factível. A solução LP, inclusive misturas, é global sobre a classe definida. O solver em ponto flutuante apenas propõe políticas e priors; a racionalização pode deixar gap. A proposta é verificada em aritmética exata.

## 3. Limite inferior de Bellman e certificado

Para qualquer prior p_i>=0, sum p_i=1, use w_i(h)=p_i l_i(h). Defina F(h) recursivamente, tomando o mínimo sobre alternativas legais:

- parar: min_t sum_i w_i(h)|t-g_i|/s_i;
- adquirir a: gamma c(h,a) sum_i w_i(h) + sum_o F(h,a,o).

F é o mínimo de perda Bayes não normalizada de cada subárvore. A prova é indução reversa: a perda é aditiva entre ramos, ações futuras podem ser escolhidas separadamente depois de observar, e uma mistura de alternativas não melhora o mínimo linear. Não é necessário dividir por probabilidades de eventos de massa zero. Na raiz D=F(root)<=V_B(gamma). O verificador percorre a árvore, recomputa as probabilidades de decisão e a perda e o custo esperados para cada i, confirma massa terminal 1 e calcula U=max_i L_i. Logo D<=V_B(gamma)<=U. Por minimax de politopos, max_p D=V_B(gamma), embora a proposta racional possa não atingir a igualdade. Se D=U, ótimo global certificado; caso contrário, apenas intervalo. O verificador usa Bellman, não o dual do LP, e não importa NumPy/SciPy.

## 4. Comparação com aquisição não adaptativa

Uma sequência fixa legal é uma lista de ações comum a todas as trajetórias estruturais, terminando em nós que permitem parar. Enumera-se todas as listas (incluindo vazia quando legal). A classe comparadora escolhe uma distribuição sobre essas listas ANTES da primeira observação e pode usar estimativas finais condicionadas ao histórico. A escolha inicial é conhecida pela própria política. Uma raiz sintética de custo zero e resultado determinístico para cada lista modela essa escolha. Portanto a otimização da classe comparadora também é exata por forma de sequência, e V_ad<=V_fixa porque qualquer estratégia fixa aleatorizada é admissível na classe adaptativa. Mesmo se ela guarda uma escolha aleatória privada, as probabilidades condicionais de decisão dadas as ações e observações anteriores não dependem do estado oculto: para um histórico fixo, a verossimilhança de observação é comum a todas as listas que o geram. Assim existe política comportamental equivalente. Com intervalos A=[D_a,U_a], F=[D_f,U_f], a vantagem pertence a [max(0,D_f-U_a),U_f-D_a]. O comparador não inclui estratégias que escolhem sequência a partir das observações (essas são adaptativas).

## 5. Controles exatos

### Contexto e complementaridade
Quatro estados (contexto,alvo)=(0,0),(0,1),(1,0),(1,1). A aquisição probe de custo 1 revela o contexto, não o alvo. Depois, A de custo 1 separa os alvos do contexto 0 e é constante no 1; B tem o papel inverso. Com orçamento 2 a política probe seguida de A ou B segundo o contexto recupera perfeitamente. A sequência fixa probe,A deixa dois alvos confundidos no contexto 1, probe,B no 0. Misturando igualmente ambas, e usando 1/2 quando há ambiguidade, o pior erro é 1/4. Sob prior uniforme, cada sequência tem perda Bayes >=1/4 (inclusive parar e probe apenas); logo 1/4 é ótimo não adaptativo. Com orçamento 0 ou 1 o ótimo é 1/2 em ambas as classes. Para gamma=1/16, o ótimo penalizado é 1/8 adaptativo e 3/8 fixo; para gamma=1/4 ou 1, ambos 1/2. Esses valores são resultados do benchmark, não uma afirmação universal.

### Aleatorização
Três estados com alvos (0,1,1). A distingue apenas o segundo estado; B apenas o terceiro. Orçamento 1. Uma aquisição fixa determinística tem risco >=1/2 porque deixa dois alvos conflitantes indistinguíveis; o melhor risco dessa classe é 1/2. Escolher A ou B com probabilidade 1/2 e emitir 1 quando a aquisição identifica o alvo 1; na saída ambígua, emitir 1/3. As perdas são 1/3 em todos os estados. Prior uniforme dá perda Bayes 1/3 para cada aquisição; portanto 1/3 é ótimo global. A estratégia é não adaptativa na sequência, mas aleatorizada. No teste de enumeração de planos puros de terminal restrito aos alvos, o melhor plano puro tem risco 1; essa quantidade não deve ser confundida com o melhor decodificador determinístico real, que tem risco 1/2.

### Dependência e custos heterogêneos
Primeira observação tem probabilidade (3/4,1/4) de resultado 0 nos dois estados. Na história 0 a segunda observação separa os estados; na história 1 ela é constante. Não é um produto iid. Com alvos (0,1), escala unitária, orçamento 2 e gamma=0, ambas as classes atingem 3/16. Com alvos (0,3), escalas (2,5), gamma=1/20, os ótimos são 111/400 (adaptativo) e 19/65 (fixo), vantagem 77/5200. Custos esperados da política adaptativa retornada: 21/20 e 3/4. O orçamento duro é 2 em ambas as trajetórias.

## 6. Propriedades gerais

Se B aumenta, o conjunto de políticas admissíveis aumenta, logo V_B(gamma) não aumenta. Para B fixo, V_B(gamma) não diminui com gamma>=0, porque custos são não negativos. A restrição de parada pode impedir a viabilidade para B pequeno. Nenhuma dessas propriedades exige independência. O objetivo penalizado é pior caso da soma, e não soma de dois piores casos separados. O risco de recuperação e o custo esperado por estado são relatados separadamente. Não se afirma que penalização resolva todas as fronteiras risco/custo esperado.

## 7. Reprodutibilidade e limites

10 novos trabalhos, 20 certificados racionais exatos, 20 novos testes; 85 trabalhos anteriores e seus relatórios reproduzidos identicamente. Testes incluem enumeração direta de vetores de perdas de planos puros em três controles, comparação com Bellman, alteração de prior, política, kernel, tabela de Bellman, lista fixa, intervalo deliberado e orçamento impossível. Teste intervalar separado [0,1] não faz parte dos 20 certificados exatos do benchmark. O verificador compartilha o contrato estrutural, mas não usa o solver. Limites de implementação: até 30 estados ocultos, 2000 nós, profundidade 6, até 128 sequências fixas e 20000 nós expandidos. A poda inclui ramos impossíveis; isso é uma escolha conservadora de definição. A árvore fornecida pode crescer exponencialmente com horizonte; não há compressão por crenças, transições de estado oculto, custo esperado como restrição separada, robustez de probabilidades condicionais, geometria vetorial, prova Lean nem validação por terceiros. Não há alegação de prioridade bibliográfica para LP em forma de sequência, Bellman ou minimax, que são técnicas clássicas. As contribuições aqui são a integração, os contratos e os controles certificados.
