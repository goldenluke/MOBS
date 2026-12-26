# Iteração 03 — Otimização combinatória certificada

## Escopo

A extensão trabalha com perda absoluta escalar, escalas positivas heterogêneas e custos aditivos racionais estritamente positivos. A geometria vetorial da 1.2 permanece disponível, mas não está integrada a este otimizador. Não há pressuposto de domínio, independência entre coordenadas observadas ou submodularidade. Os teoremas abaixo especializam dualidade e otimização por geração de restrições; não se reivindica prioridade bibliográfica.

## 1. Seleção por marginalização de um experimento conjunto

Seja K um kernel sobre um alfabeto finito de tuplas distintas x=(x_1,...,x_d). Para J subset {1,...,d}, o kernel marginal é

    K^J[i,y] = sum_{x: x_J=y} K[i,x].

O conjunto vazio tem uma saída. Cada coordenada pode ter qualquer número finito de valores não negativos inteiros usados como rótulos; as dependências já estão contidas no kernel conjunto. Não se multiplica marginal por marginal. Se A subset B, existe uma projeção determinística de K^B para K^A. Pelo princípio de pós-processamento, S(K^B) <= S(K^A). O mesmo vale para cada nível do perfil e cada valor de Bayes com prior fixo: pode-se usar o decodificador da projeção menos informativa na mais informativa.

## 2. Intervenção ideal por separação de saídas

Se T é um conjunto de colunas, preserve todas as colunas não selecionadas, anule as selecionadas e acrescente uma saída exclusiva por histórico i, com massa sum_{v in T} K[i,v]. Isso preserva a estocasticidade. O decodificador pode responder g_i nessa saída, com perda nula. Assim, para qualquer prior lambda,

    B_{K^T}(lambda) = sum_{v not in T} c_v(lambda),
    c_v(lambda) = min_x sum_i lambda_i K[i,v] |x-g_i|/s_i.

Pela dualidade, o valor residual é S(T)=max_lambda sum_{v not in T} c_v(lambda). Esta é uma intervenção abstrata que separa os estados, não uma garantia de realizabilidade de uma operação externa. Para uma modificação que mantém as colunas fora de T intactas e redistribui a massa restante em novas saídas, o valor minimax não pode ser menor que S(T), pois as contribuições de Bayes das novas saídas são não negativas. Para T vazio, as saídas exclusivas acrescentadas têm massa zero. Para T1 subset T2, S(T2)<=S(T1).

## 3. Dois problemas discretos

Cada item j possui custo c_j>0; C(J)=sum_{j in J} c_j e F={J: C(J)<=B}. O orçamento B>=0 é obrigatório, também na minimização de custo. O primeiro problema é min_{J in F} S(J); o segundo é min_{J in F: S(J)<=tau} C(J), para tau>=0. Pode haver inviabilidade do segundo problema. O primeiro sempre admite o conjunto vazio. Empates em risco não implicam menor custo global; o desempate do mestre serve apenas para tornar o percurso determinístico. A minimização de custo é um objetivo distinto.

## 4. Mestre e geração de cortes

Para qualquer prior admissível p, B_J(p)<=S(J) para todo J. Mantenha um banco P_t de priors dos subproblemas avaliados. A função

    L_t(J)=max({0} union {B_J(p): p in P_t})

é uma cota inferior simultânea para todo candidato. Para seleção, B_J(p) é recomputado sobre o kernel marginal (corte funcional discreto, não linear em geral). Para intervenção, o corte é linear em variáveis binárias x_v:

    z >= sum_v c_v(p)(1-x_v).

A implementação não delega a prova do mestre a um MILP numérico: enumera todas as decisões de orçamento admissível e calcula as cotas com frações. Para risco, seleciona a menor cota L_t(J) e usa o melhor U de um decodificador verificado como incumbente. Logo min_J L_t(J) <= ótimo <= incumbente; se coincidem, há prova de otimalidade. Para custo, descarte os J com L_t(J)>tau; o menor custo restante é limite inferior. Um decodificador com U<=tau fornece limite superior de custo. Se nenhum candidato resta, o problema é inviável. Se os limites de custo coincidem, há ótimo certificado. Igualdade com tau é admissível; apenas desigualdade estrita exclui.

Cada avaliação propõe uma ação e um prior com D<=S(J)<=U. A adição desse prior garante L_{t+1}(J)>=D. Quando D=U, o candidato fica exatamente limitado. Se o mestre retornar a um candidato já avaliado e a lacuna não fechou, devolve intervalo em vez de repetir ou alegar otimalidade. Um limite de passos também interrompe com intervalo válido; null no extremo superior significa ausência de incumbente certificado, não zero. Em custo, ambos os extremos null com status infeasible denotam inviabilidade certificada. Se todos os oráculos fecham exatamente e não há limite de passos, o algoritmo termina em no máximo |F| avaliações, pois um candidato já avaliado não pode permanecer selecionável antes da condição de parada: em risco L(J)=S(J)>=incumbente; em custo ou L(J)>tau ou há incumbente de custo <=C(J).

O verificador reconstitui F, marginalizações/separações, cada escolha determinística do mestre, perdas primal, valores duais, cortes, critérios de parada e limites finais. Ele calcula os cortes diretamente no kernel transformado por enumeração dos alvos, sem utilizar o atalho aditivo de intervenção nem importar o gerador. O contrato de validação de entradas e primitivas racionais do Core são compartilhados; independência refere-se ao algoritmo de verificação e ao solver. A referência exaustiva opcional fornece certificados de todos os candidatos para comparação, mas não participa da prova do mestre. Os custos e os limites são exatos, não comparados por tolerâncias de ponto flutuante.

## 5. Contraexemplos à submodularidade do ganho

Defina G(J)=S(vazio)-S(J). Para duas coordenadas binárias com quatro históricos determinísticos e alvo XOR, cada coordenada isolada deixa S=1/2, e ambas juntas deixam S=0. Assim G({1})=G({2})=0, G({1,2})=1/2. Isso viola a desigualdade submodular. O mesmo ocorre para intervenção no kernel [[1,0],[1,0],[0,1],[0,1]], alvos [0,1,0,1]. Intervir em uma coluna deixa a outra obstrução intacta. Intervir nas duas elimina ambas. Não se presume garantia clássica de aproximação gulosa por submodularidade. Um teste adicional usa duas linhas com distribuições de paridade oposta e marginais idênticas: evidencia a necessidade de preservar dependências no kernel conjunto.

## 6. Referência e limites

16 novos trabalhos: 14 ótimos certificados, 1 inviabilidade certificada, 1 execução deliberadamente interrompida com intervalo. Nos 15 casos conclusivos, 129 decisões admissíveis na enumeração de referência, 37 avaliações do oráculo minimax na rota por cortes (92 evitadas; 71,32%). Seleção: 34/20; intervenção: 95/17, respectivamente decisões e avaliações. São contagens de subproblemas, não aceleração de tempo; o mestre ainda percorre todas as decisões, e a auditoria opcional resolve também as referências. O caso interrompido é excluído dessas porcentagens. 171 novos certificados com gap zero, dos quais 38 são da rota por cortes (inclui o caso interrompido) e 133 da referência exaustiva. 50 trabalhos anteriores preservados byte a byte em seus objetos JSON. Total de 66 trabalhos, 882 certificados exatos, 68 testes aprovados. Não há evidência de superioridade geral, nem avaliação de escala industrial ou por terceiros.

Limites: 12 itens, 4096 candidatos, até 2 milhões de células agregadas estimadas (inclui saídas exclusivas), além dos limites do Core. Complexidade exponencial em d, custo adicional de cálculo dos cortes e armazenamento de kernels transformados. A próxima extensão poderá usar mestre MILP com prova exata, ramificação e limites, custos não aditivos, objetivos multifuncionais ou perdas vetoriais. A versão atual não resolve otimização global sobre todos os possíveis codificadores nem generaliza a intervenção para transformações arbitrárias.
