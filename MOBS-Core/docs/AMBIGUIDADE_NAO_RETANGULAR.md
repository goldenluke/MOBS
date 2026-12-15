# MOBS 1.6.9 — Ambiguidade contínua não retangular

## Contrato

Dois modelos racionais M0 e M1 compartilham a árvore observável, custos, estados, alvos, perdas e regras estruturais de parada. A natureza escolhe um único parâmetro θ ∈ [0,1] para toda a trajetória. Cada linha conjunta de transição e observação é M(θ) = (1−θ)M0 + θM1. O decisor não recebe θ. A mistura é realizada nas linhas condicionais, não no sorteio de um modelo inteiro. O mesmo θ é utilizado em todas as linhas e etapas; portanto as escolhas não são retangulares em geral.

A classe finita de extremos está contida no segmento; o segmento está contido no produto dos fechos convexos das linhas extremas. A inclusão implica V_ext ≤ V_seg ≤ V_ret para um mesmo objetivo e restrições robustas. A avaliação retangular de uma política não equivale à avaliação persistente.

O objetivo é minimizar, sobre políticas comportamentais compartilhadas, max_i sup_θ R_i(π,θ), com R incluindo a perda vetorial terminal e opcionalmente penalização de custo. Opcionalmente sup_θ C_i(π,θ) ≤ B_i em cada cenário. O orçamento rígido por caminho segue a poda conservadora do Core. Os perfis reotimizam a política para todas as subfamílias dos cenários iniciais, mantendo o segmento fixo.

## Teorema 1: polinomialidade

Para uma política fixa, cada valor condicionado de risco e custo é um polinômio racional em θ de grau no máximo H, o horizonte estrutural. Demonstração por indução: nas folhas a perda é constante; a recursão pondera valores filhos por probabilidades afins em θ, aumentando o grau em no máximo um. Os custos imediatos e probabilidades da política não dependem de θ quando condicionados ao histórico. A agregação pela distribuição inicial é linear. Não se substitui θ por parâmetros independentes em nós diferentes.

A redução finita de decodificadores poliédricos da versão 1.6.6 permanece válida: sua dominância vale estado a estado, uniformemente em θ. A programação linear em forma de sequência para uma família finita de parâmetros conserva a política comum.

## Teorema 2: certificado contínuo por Bernstein

Para p(θ)=Σ_{j=0}^d c_j θ^j, os coeficientes na base de Bernstein de grau d são b_k=Σ_{j≤k} c_j binom(k,j)/binom(d,j). A base é não negativa e soma um, logo min b ≤ p ≤ max b. O algoritmo de de Casteljau subdivide o intervalo ao meio com aritmética racional. O máximo dos coeficientes de todas as folhas fornece U; o maior valor de p nos extremos das folhas fornece L e uma testemunha θ*. Então L ≤ max_[0,1] p ≤ U. O refinamento não aumenta U nem diminui L. Se L=U, a maximização contínua da política é exata. O oráculo pode terminar por tolerância ou limite de subdivisões, mantendo a validade mesmo quando a lacuna não fecha.

A avaliação usa uma recursão polinomial exata, sem amostragem como justificativa do limite superior. O teste de consistência confronta a avaliação em 21 parâmetros racionais com a avaliação direta do Core. A mesma rotina racional de avaliação é usada pelo gerador e pelo verificador; a proposta LP não é importada pelo verificador.

## Teorema 3: certificação minimax

Para T ⊂ [0,1] finito, o problema mestre impõe todas as restrições para os cenários (i,θ), θ ∈ T. Seu certificado de Bellman fornece D ≤ V_seg, pois remove restrições de risco e custo. Uma política cuja cota superior de custo é ≤ B_i para todos i é factível no segmento inteiro; o máximo das cotas de risco fornece U ≥ V_seg. Logo D ≤ V_seg ≤ U. Uma inviabilidade estrita do mestre implica inviabilidade do segmento. O solver inclui os dois extremos, acrescenta parâmetros testemunhados pelo oráculo para risco e custo e conserva a melhor política robustamente factível. Se não encontra política factível, sem prova de inviabilidade, declara unresolved. Igualdade racional D=U implica ótimo global. O procedimento não afirma término exato universal.

## Teorema 4: extremos insuficientes e preço da retangularização

Dois passos sem observações: no primeiro, o estado torna-se 1 com probabilidade θ, independentemente do anterior. No segundo, se estiver em 1, permanece com probabilidade 1−θ; o estado 0 é absorvente. O alvo binário terminal tem probabilidade p(θ)=θ(1−θ) de valer 1. Com perda absoluta e estimativa constante a∈[0,1], o risco é p+a(1−2p). Como p≤1/4, a=0 é uniformemente ótimo. Assim V_ext=0 e V_seg=1/4. A escolha retangular permite produzir o alvo 0 ou 1 com certeza; portanto V_ret=1/2. As três grandezas são distintas. O teste computacional compara as três. Com alvo (x,x) e L1, os riscos dobram. Para p(θ)=θ(1−θ)^2, o máximo analítico é 4/27 em θ=1/3; o oráculo racional adaptativo fornece um intervalo estreito sem presumir que o ponto máximo seja diádico.

Para custos, dois ensaios observáveis: o primeiro aciona o segundo com probabilidade θ; somente a falha no segundo (probabilidade 1−θ) força pagamento de 1. O pior custo esperado é 1/4, embora os custos nos extremos sejam zero. Orçamento 1/8 é inviável; orçamento 1/4 é factível. A prova dual do primeiro caso tem violação 1/8.

## Limites

Ambiguidade afim com um parâmetro persistente em intervalo fechado; não implementa conjuntos não retangulares arbitrários, parâmetros multidimensionais, restrições polinomiais gerais, distribuições sobre parâmetros com informação lateral, horizonte infinito ou estimação estatística. Os limites herdados de horizonte, estados, perfis, tamanho do mestre e decodificadores se mantêm. Até 256 subdivisões por polinômio, 32 rodadas e 32 modelos no mestre (com limites agregados adicionais). Os certificados podem ficar intervalares; o limite de recursos também pode deixar a viabilidade inconclusiva. A tolerância do oráculo é apenas um critério de parada da avaliação de uma política, não uma promessa de tolerância do ótimo minimax global. As técnicas de Bernstein, de Casteljau, forma de sequência e geração de restrições são clássicas; nenhuma reivindicação de prioridade bibliográfica.
