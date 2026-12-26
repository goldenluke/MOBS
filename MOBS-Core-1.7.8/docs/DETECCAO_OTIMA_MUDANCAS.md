# Detecção ótima de mudanças: limites sem hipóteses, minimax finito e testes não paramétricos

MOBS Core 1.6.26. Escopo exclusivamente matemático e sintético. A expressão "sem hipóteses" é interpretada como ausência de uma distribuição paramétrica nula conhecida, e não como ausência absoluta de restrições: esta última torna a detecção universal impossível. A extensão não reivindica optimalidade sob os critérios infinitos de Lorden ou Pollak.

## 1. Impossibilidade informacional

Sejam P e Q leis dos históricos observáveis até o tempo t. Para qualquer evento A de alarme (incluindo uma semente aleatória independente da natureza),

    Q(A) <= P(A) + TV(P,Q).

Isso segue da definição da variação total ou da contração por um canal de decisão. Portanto, se P é uma lei nula, Q uma alternativa e P(A)<=alpha, a potência não supera min(1,alpha+TV(P,Q)). Se as leis observáveis coincidem, a potência não supera alpha, mesmo que suas estruturas ocultas sejam completamente diferentes. Se a alternativa pode se aproximar arbitrariamente da nula em TV, não existe potência uniformemente maior que alpha em horizonte fixo. Por exemplo, Bernoulli(p) antes e Bernoulli(p+delta) depois da mudança admite acoplamento por uniformes comuns: a TV do histórico com m observações posteriores é <=1-(1-|delta|)^m<=m|delta|. Fazendo delta tender a zero obtemos a impossibilidade uniforme, sem confundir a alternativa fixa identificável com a classe que contém mudanças arbitrariamente pequenas.

Se a classe nula contém todas as leis observacionais possíveis, contém também a lei de qualquer alternativa. Uma regra de nível alpha não pode então ter potência maior que alpha contra nenhuma alternativa. Sob horizonte infinito, equivalência observacional em todos os prefixos implica equivalência para qualquer evento mensurável de alarme finito, pela continuidade de probabilidades. Não existe solução universal apenas a partir da escolha de um algoritmo melhor.

## 2. Contrato de decisão

Cada cenário i contém H kernels conjuntos M_{i,t,a}(x;o,y) estocásticos e uma distribuição inicial. O estado físico não é observado. As ações e observações têm alfabetos finitos comuns; a cardinalidade oculta pode variar entre cenários, mas não dentro de cada cenário. O tempo t conta observações já recebidas, de 0 a H. O marcador nu_i é o índice (1..H) da primeira observação pós-mudança; None representa um cenário nulo. O catálogo é fixado antes da interação. Não se pressupõe que o mero rótulo nu implique identificabilidade; o usuário especifica os kernels e sua semântica de mudança. O inicial deve ser idêntico nos kernels de uma mesma trajetória, pois só é utilizado em t=0.

O decisor pode alarmar, desistir definitivamente de alarmar ou escolher uma aquisição permitida pelo orçamento rígido. O alarme é único. Um alarme válido para i alternativo ocorre quando nu_i<=tau<=H. Definimos

    F_i(tau) = 1{tau<=H e (i nulo ou tau<nu_i)};
    L_i(tau) = tau-nu_i se o alarme e valido;
               H+1-nu_i em caso contrario.

A perda penaliza um falso alarme precoce tanto quanto a ausência de um alarme válido. Não é o atraso condicional de Lorden/Pollak nem a média de tempo até falso alarme (ARL). A opção `criterion='miss'` usa perda 1 se não houver alarme válido e 0 caso contrário. `None` na política significa nunca mais alarmar; o momento efetivo para a penalidade é H+1. O orçamento limita o custo de aquisições por trajetória, inclusive em histórias impossíveis. Aleatorização privada no início entre árvores determinísticas é admissível; a mistura de árvores representa todas as políticas comportamentais com memória perfeita em horizonte finito.

Para conjunto J de alternativas e catálogo nulo N fixo, o valor é

    V(J) = min_pi max_{i in J} E_i L_i(pi)
    sujeito a E_i F_i(pi)<=alpha para i em N uniao J.

A política nunca-alarmar garante factibilidade para todo alpha em [0,1]. Os riscos são limitados por H (ou 1 para miss). O perfil A_k=max_{1<=|J|<=k} V(J) é monotônico. A restrição de falso alarme das alternativas é incluída apenas quando estas entram na subfamília; as restrições nulas permanecem fixas. Não se transfere automaticamente a lei multiplicativa de perdas terminais, nem a lei aditiva sem examinar as mudanças de classe factível.

## 3. Teorema da dualidade e oráculo de Bellman

Denote por p as árvores determinísticas admissíveis. Escreva L_ip e F_ip para os riscos e falsos alarmes exatos. O mestre linear é

    min z
    sum_p w_p L_ip <= z (i em J)
    sum_p w_p F_ip <= alpha (i em N uniao J)
    w>=0, sum w=1.

Como há finitas árvores e existe uma política factível, dualidade forte linear dá

    V = max_{lambda in simplex(J), mu>=0}
           [min_p (sum_i lambda_i L_ip + sum_i mu_i F_ip) - alpha sum_i mu_i].

Qualquer lambda/mu admissível fornece um limite inferior. Qualquer mistura com falsos alarmes verificados fornece um limite superior. Não é necessário confiar na solução numérica. Para a melhor resposta, mantém-se massa não normalizada v_i(x)=P_i(h,X=x). Após ação a e observação o, v'_i=v_i M_{i,t,a,o}. Seja f(t,v,alarm) a soma ponderada das perdas e falsos alarmes terminais, cada qual multiplicado pela massa total de v_i. A recursão é

    B(t,b,v) = min { f(t,v,False), f(t,v,True),
                     min_{a:c_a<=b} sum_o B(t+1,b-c_a,v') }.

No tempo H não há aquisição adicional. A prova é indução reversa, com linearidade em massas e decomposição por ramos disjuntos. O verificador avalia todas as folhas, inclusive aquelas de massa zero. O algoritmo usa LP de mestre restrito e gera uma coluna por melhor resposta exata. Em aritmética ideal, quando a coluna não melhora o dual do mestre, os limites coincidem; na prática o limite de iterações e a reconstrução racional podem impedir fechamento. Se a mistura racionalizada ultrapassar alpha, sua massa de políticas é reduzida e o restante colocado na política nunca-alarmar. Esse reparo é exatamente factível, inclusive alpha=0. Os multiplicadores não negativos arredondados são testemunhas válidas mesmo sem optimalidade. O limite inferior inclui também a cota informacional da seção seguinte.

## 4. Teorema do máximo TV sob aquisição adaptativa

Para i,j, computamos a máxima TV entre históricos observáveis até t, respeitando o orçamento. Seja v_i,v_j a massa não normalizada. Na folha, a contribuição L1 é |sum v_i-sum v_j|. Em cada nó, pode-se parar ou maximizar, entre ações factíveis, a soma das contribuições dos ramos. Dividir o resultado inicial por dois dá exatamente a máxima TV sobre as árvores determinísticas. A prova usa a decomposição da TV em soma de diferenças absolutas nas folhas e a indução na árvore. Misturas privadas não aumentam o máximo, pela contração e convexidade da TV. Denote esse valor por Delta_ij(t). Ele limita a diferença das probabilidades de qualquer evento de alarme até t, inclusive sob políticas aleatorizadas.

Se i alternativo e j nulo, para A_t={nu_i<=tau<=t}, temos P_i(A_t)<=alpha+Delta_ij(t). Como a perda de atraso penalizada satisfaz, ponto a ponto,

    L_i = sum_{t=nu_i}^H 1{A_t nao ocorreu},

segue

    V(J) >= max_{i in J} sum_{t=nu_i}^H max(0,1-alpha-min_{j in N} Delta_ij(t)).

Para `miss`, basta a contribuição em t=H. O limite é exato para uma única alternativa observacionalmente idêntica a um nulo: sortear alarme no instante nu com probabilidade alpha e nunca alarmar no restante atinge (H+1-nu)(1-alpha). Essa identidade não implica optimalidade da mesma regra quando nu é desconhecido. O verificador reconstrói TV para cada par e prefixo, sem resolver LP. A classe contém mudanças ocultas genuínas (por exemplo, identidade vs alternância dos estados com observação constante) que são indetectáveis.

## 5. Teorema de redução de uma classe nula não paramétrica

Uma lei binária permutável sobre H observações atribui a mesma probabilidade a todas as palavras de mesma contagem K de uns. Portanto é uma mistura convexa das H+1 leis U_K uniformes sobre as palavras de peso K. Para qualquer alarme, a restrição sup_{P permutavel} P(alarme)<=alpha equivale exatamente a U_K(alarme)<=alpha para todo K. Não é necessário conhecer a probabilidade marginal nem pressupor independência. Cada U_K é implementada por uma urna sem reposição: no tempo t, com x uns restantes, a probabilidade de 1 é x/(H-t), e o estado seguinte é x-1 se saiu 1, x caso contrário. Estado inicial K. O produto das probabilidades de qualquer palavra com K uns é 1/binom(H,K). Estados impossíveis recebem linhas estocásticas arbitrárias e nunca são atingidos. Assim, `exchangeable_change_detection` resolve exatamente, quando os certificados fecham, o problema de minimax finito contra toda a classe nula permutável binária, com uma coleção finita declarada de alternativas. O wrapper reconstrói e verifica todos os H+1 extremos. Não aceita uma seleção incompleta desses extremos. A implementação usa uma única ação de observação `a`, alfabeto `0,1`, H<=8.

### Exemplo analítico

H=4, alternativa determinística 0011, nu=3. Um alarme válido no tempo 3 sobre o prefixo 001 pode ocorrer com probabilidade p<=4alpha, porque sob U_1 o prefixo tem probabilidade 1/4. A probabilidade total q de alarme válido até 4 deve satisfazer q<=6alpha, pois U_2 atribui probabilidade 1/6 a 0011. Obtemos p<=q<=1 e perda 2-p-q. As cotas são simultaneamente atingíveis com alarmes somente em 001 (tempo 3) e 0011 (tempo 4), com probabilidades adequadas. Portanto V=2-min(1,4alpha)-min(1,6alpha). Para alpha=1/6: 1/3; para alpha=1/20: 3/2. Para perda de não detecção e alpha=1/6, V=0. Os três controles fecham racionalmente.

## 6. Teste condicional exato e optimalidade local

Para dois blocos binários com n,m observações e K sucessos totais, sob permutabilidade o número X de sucessos no segundo bloco possui lei hipergeométrica

    P(X=x|K) = binom(K,x) binom(n+m-K,m-x)/binom(n+m,m).

O valor-p bilateral é a probabilidade condicional de uma diferença absoluta de proporções pelo menos tão grande quanto a observada; esta convenção não é necessariamente a mesma de todos os testes de Fisher bilaterais. Todos os coeficientes combinatórios são inteiros. O p-valor é superuniforme condicionalmente e marginalmente: a probabilidade de sua cauda cumulativa não exceder u é <=u, inclusive com empates.

Sob alternativa de dois blocos Bernoulli independentes com probabilidades p,q interiores a (0,1), condicionada à contagem K, a razão de verossimilhança em relação à lei hipergeométrica nula é proporcional a omega^x, com omega=[q/(1-q)]/[p/(1-p)]. Para q>p ela é crescente; para q<p decrescente. Por Neyman-Pearson a regra de rejeitar primeiro os maiores (ou menores) valores de x, aleatorizando na fronteira para atingir alpha, é uniformemente mais potente dentro dos testes de tamanho condicional <=alpha para a direção pré-especificada. A implementação devolve a probabilidade de rejeição (não executa um sorteio). Isso também cobre casos degenerados com uma única contagem possível, nos quais a regra só pode aleatorizar. Não é um teste bilateral uniformemente mais potente nem uma regra sequencial globalmente ótima. A restrição ao tamanho condicional é necessária no enunciado; o teste tem nível incondicional alpha sob qualquer lei nula permutável.

## 7. Varredura sequencial válida a qualquer instante

O `permutation_change_scan` aceita uma sequência categórica com K categorias. Para cada tempo t>=2, examina todas as divisões do prefixo (modo prefix) ou os pares de blocos adjacentes de mesmo tamanho terminados em t (modo balanced). Para cada categoria usa a variável indicadora de pertencimento à categoria e o teste hipergeométrico bilateral da seção anterior. Se W_t é a quantidade de janelas, o nível local é

    a_{t,w,c}=alpha/[t(t-1) W_t K].

Alarma na primeira rejeição. Como sum_{t>=2} 1/[t(t-1)]=1, a união de todos os eventos de rejeição tem probabilidade <=alpha sob uma sequência nula permutável. A prova não usa independência entre janelas nem supermartingales. A escolha do modo e alfabeto é pré-especificada; não se permite escolher entre vários modos depois sem correção. A seleção de um subconjunto de instantes é coberta por contabilizar todos os instantes possíveis. O relatório expõe o nível local, menor p-valor, divisão, categoria, quantidade de testes e alpha gasto. A versão explícita limita o log a 256 observações; a garantia matemática de gasto é independente do horizonte máximo. Reiniciar o detector repetidamente com o mesmo alpha não preserva a garantia global: requer alocação entre reinícios. O teste não é válido para todo processo estacionário dependente; permutabilidade é mais forte e distinta. Não é garantido detectar mudanças na estrutura de dependência que preservem marginais de categoria. A ausência de alarme não prova ausência de mudança.

## 8. Garantia de potência sob separação explícita

Considere duas janelas adjacentes puras de tamanho w, independentes, com uma categoria cuja probabilidade muda por pelo menos delta>0. Suponha que a varredura balanced inclua o tempo t=nu+w-1 e que haja w amostras pré-mudança disponíveis. Por Hoeffding e união de dois eventos, com probabilidade pelo menos 1-4 exp(-w delta^2/8), ambas as proporções empíricas se afastam de suas médias em no máximo delta/4. A diferença empírica então é >=delta/2. Sob a distribuição de permutação dos dados agrupados, a média de uma amostra sem reposição de w indicadores tem cauda bilateral limitada por 2 exp(-2 w (delta/4)^2)=2 exp(-w delta^2/8), pois metade da diferença entre médias dos blocos é o desvio da média da população agrupada. Portanto, se

    2 exp(-w delta^2/8) <= alpha/[t(t-1) floor(t/2) K],

ocorre alarme até t com probabilidade pelo menos 1-4 exp(-w delta^2/8), incluindo a possibilidade de alarme anterior. Isso é potência de alarme até t, não probabilidade de alarme correto após nu; subtrair a probabilidade de alarme precoce quando o prefixo nulo é permutável fornece uma cota para alarme válido. Para a verificação racional usamos exp(-x)<=2^{-floor(x)}, com expoente limitado a 256 (arredondamento conservador). `change_scan_power` calcula a condição suficiente e não afirma necessidade. O limite vale para uma varredura conceitualmente estendida; o módulo explícito opera até 256. Para t maior, o resultado é uma garantia teórica, não execução da varredura. Se a mudança tem TV>=epsilon no alfabeto categórico, alguma coordenada difere por >=2epsilon/K, fornecendo uma escolha de delta. Nenhuma potência universal é prometida para mudanças arbitrariamente fracas ou sem permanência suficiente.

## 9. Controles, limites e complexidade

- `minimax_change_detection`: até 32 cenários, H<=12, trabalho estimado de Bellman <=2 milhões, 256 colunas, 128 iterações, perfil exaustivo até seis alternativas. O problema geral continua exponencial no horizonte; perfis também no número de alternativas.
- `exchangeable_change_detection`: H<=8, uma ação binária e H+1 extremos reconstruídos. As alternativas ainda precisam ser especificadas; não há optimalidade para toda alternativa concebível.
- `conditional_split_test`: até 4096 observações, direção especificada. `permutation_change_scan`: até 256 observações, 16 categorias; a soma direta das caudas hipergeométricas é polinomial em t, mas não otimizada para fluxos longos.
- `change_scan_power`: limites conservadores analíticos; nenhum modelo estimado é declarado verdadeiro por esse certificado.
- Os relatórios `exact=1` de testes estatísticos significam cálculo combinatório exato ou verificação exata da desigualdade, não prova de potência igual a 1, nem optimalidade global do detector. Nos problemas minimax, exact significa igualdade das cotas inferior e superior.
- O código de geração usa SciPy e NumPy apenas para LP. O verificador usa biblioteca padrão, reconstruindo massas, árvores, TV, hipergeométricas, restrições de nível e cobertura dos cenários.
- O usuário deve declarar quais alterações definem a alternativa, e qual critério de falso alarme e atraso é relevante. Não há solução de quickest detection infinita geral, adversário endógeno, permutabilidade desconhecida ou mudanças em dependência arbitrária.

## 10. Referências de contexto (instrumentos clássicos)

- H. V. Poor e O. Hadjiliadis, *Quickest Detection*, Cambridge University Press, 2009.
- A. G. Tartakovsky, I. V. Nikiforov e M. Basseville, *Sequential Analysis: Hypothesis Testing and Changepoint Detection*, CRC Press, 2014.
- Revisão de critérios de detecção rápida: https://pmc.ncbi.nlm.nih.gov/articles/PMC5514354/ .
- J. Neyman e E. S. Pearson, On the Problem of the Most Efficient Tests of Statistical Hypotheses, 1933, DOI 10.1098/rsta.1933.0009.
- Documentação da lei hipergeométrica condicional e do teste exato de Fisher: https://www.stat.ethz.ch/R-manual/R-devel/library/stats/html/fisher.test.html .
- W. Hoeffding, Probability Inequalities for Sums of Bounded Random Variables, JASA 58, 1963, DOI 10.1080/01621459.1963.10500830.
- R. Bardenet e O.-A. Maillard, Concentration inequalities for sampling without replacement, Bernoulli 21(3), 2015, DOI 10.3150/14-BEJ605.

As provas do contrato finito e da integração cardinal são apresentadas para o MOBS, sem reivindicação de prioridade científica. Testes e exemplos não substituem revisão matemática externa nem validação em dados independentes.
