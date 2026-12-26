# MOBS 1.6.5 — Leis cardinais adaptativas condicionais e saturação

## 1. Contrato e impossibilidade irrestrita

Para uma família finita I de cenários, A_k=max_{0<|J|<=k} V(J), com V(J)=inf_pi max_{i em J} R_i(pi). O processo, estados, alvos, escalas, admissibilidade estrutural e espaço de políticas não mudam com J. Restrições de custo esperado por cenário são mantidas apenas nos índices de J. Misturas privadas de políticas são permitidas.

Não existe constante multiplicativa positiva dependente somente de k,ell e da dimensão escalar que assegure A_k >= c A_ell para todo k<ell e todo problema adaptativo irrestrito. Para n>=2, use n estados, alvos binários alternados, e uma cobertura de pares de alvos opostos: pares disjuntos quando n é par, mais o par (n-2,n-1) em indexação zero quando n é ímpar. Há ceil(n/2) experimentos determinísticos, cada um funde somente seu par e distingue todos os demais. Orçamento de uma aquisição e parada permitida. Cada subfamília própria é recuperada perfeitamente escolhendo um experimento cujo par contém um estado ausente. Sob prior uniforme, cada experimento tem risco de Bayes 1/n, e parar não melhora esse valor. Para o limite superior, atribua cada estado a um par incidente; dê a cada experimento probabilidade igual ao número de estados atribuídos ao par dividido por n. Se ambos foram atribuídos, estime 1/2 na colisão; se só um, estime o alvo oposto ao dele. Cada estado tem perda esperada 1/n. Portanto A_k=0 (k<n), A_n=1/n. A construção é válida para qualquer n>=2; os controles n=4,5,6 foram calculados.

## 2. Lei binomial por união de testemunhas

Hipóteses: menu finito completo de q planos determinísticos de aquisição (um plano especifica ações e parada para todos os históricos observáveis, mas deixa o decodificador livre), restrições estruturais comuns, sem restrições adicionais de custo esperado por cenário. Permitem-se mistura dos planos e decodificadores específicos de cada plano/histórico. Cada plano possui perdas esperadas separáveis pelos históricos terminais, com ações em R^r e perdas finitas convexas não negativas; cada problema local de Bayes possui minimizador. Custos não negativos do plano que independem do decodificador podem ser somados à perda. O resultado vale também para árvores condicionais com transições de estado, caso a perda terminal ponderada por cada cenário satisfaça essas hipóteses. A política nunca conhece o estado oculto. Em uma árvore finita, todo comportamento aleatorizado é uma mistura de planos puros completos; a otimização de Bayes de um menu completo equivale ao mínimo dos valores de Bayes dos planos.

Defina d=q(r+1). Então, para d<=k<=ell<=n,

    A_k >= C(k-1,d-1)/C(ell-1,d-1) * A_ell.

Se d>ell, a garantia multiplicativa genérica é zero abaixo de ell; em k=ell é identidade. Para r=1 o limiar é 2q, e q=1 recupera a lei escalar estática. A família da seção 1, n=2q, prova que a primeira ordem universalmente positiva 2q é ótima em função de q no caso escalar. Não se demonstrou optimalidade dos coeficientes para q>1.

### Demonstração

Escolha uma subfamília de ordem ell e um prior lambda ótimo (ou um prior que fornece um limite D>=0; nesse caso toda a prova usa D). Seja h o tamanho do suporte do prior. Para cada plano e, denote B_e(lambda) seu risco de Bayes. A dualidade minimax dá D=min_e B_e(lambda); para o prior ótimo D=V(J). A separabilidade pelos históricos terminais permite decompor cada contribuição de Bayes em componentes balanceadas de suporte <=r+1. De fato, num minimizador local x*, escolha subgradientes z_i com soma ponderada zero. O cone de pesos positivos balanceados é gerado por raios de suporte <=r+1: para suporte maior, uma dependência linear preserva balanceamento e permite decompor até reduzir suporte. As componentes compartilham x* como minimizador, conservam o peso original e o valor; a não negatividade das perdas garante valores não negativos. Custos fixos do plano geram componentes de suporte unitário. Assim há pesos c_{e,T}>=0, |T|<=r+1, soma B_e(lambda), tais que para toda subfamília H:

    lambda(H) B_e(lambda_H) >= sum_{T subset H} c_{e,T}.

Aqui lambda_H é o prior normalizado em H quando lambda(H)>0. Se D=0 a desigualdade desejada é trivial. Caso D>0, normalize cada medida c_e por B_e e tome qualquer acoplamento dessas q distribuições (por exemplo o produto). Transfira a massa D do acoplamento para a união S=T_1 union ... union T_q. Obtêm-se pesos W_S>=0, |S|<=d, soma W_S=D. Para cada H, o evento S contido em H implica T_e contido em H para todo e. Logo

    sum_{S subset H} W_S <= min_e sum_{T subset H} c_{e,T}
                         <= lambda(H) min_e B_e(lambda_H)
                         <= lambda(H) A_k, se |H|<=k.

Escolha uniformemente H com k elementos do suporte (quando k<=h). A massa esperada lambda(H) é k/h; uma união de cardinalidade s sobrevive com probabilidade C(k,s)/C(h,s). Portanto:

    A_k >= sum_S W_S C(k-1,|S|-1)/C(h-1,|S|-1).

Termos com |S|>k são zero. Se k>=h usa-se o limite D. Como o coeficiente diminui com o tamanho da união, e h<=ell, segue a lei uniforme. Maximizar sobre subfamílias de ordem ell conclui a prova. A cota por distribuição efetiva de tamanhos é em geral mais informativa que a cota uniforme. Além disso, escolher explicitamente H maximiza sum_{S subset H} W_S/lambda(H), e avaliar diretamente min_e B_e(lambda_H) pode estreitar ainda mais o limite.

## 3. Lei por testemunhas separadas (segunda cota multiplicativa)

Se k_1+...+k_q<=k, cada k_e>=r+1, então

    A_k >= A_ell / [ sum_e C(ell-1,r)/C(k_e-1,r) ].

Para cada plano e, a mesma decomposição de Bayes e média sobre k_e-subfamílias garante um prior p_e de suporte <=k_e com B_e(p_e)>=b_e A_ell, b_e=C(k_e-1,r)/C(ell-1,r). Misture p_e com pesos t_e=(1/b_e)/sum_f(1/b_f). Como cada B_e é côncavo e não negativo, B_e(sum t_f p_f)>=t_e B_e(p_e)>=A_ell/sum_f(1/b_f). A união dos suportes tem tamanho <=k. Pela dualidade minimax a cota vale. Para r=1, a alocação equilibrada dos k_e é ótima dentro desta fórmula (a função 1/(x-1) é convexa). A implementação usa essa alocação. A lei é combinada com a binomial, não a substitui. Exemplo analítico: ell=20, q=2, k=4, r=1; os fatores são 1/969 e 1/38, respectivamente. Os fatores não constituem prova de que a segunda constante é ótima.

## 4. Lei aditiva universal sob perdas limitadas

Para qualquer classe comum de políticas que admite misturas privadas, sem restrições de viabilidade específicas da subfamília, suponha 0<=R_i(pi)<=M (é suficiente limitar as políticas que aproximam os ótimos e suas misturas). Para toda subfamília de ell cenários e todos os subconjuntos de tamanho k, tome políticas epsilon-ótimas, e faça a mistura uniforme delas. Cada cenário pertence à fração k/ell desses subconjuntos. Assim V(J)<= (k/ell)(A_k+epsilon)+(1-k/ell)M. Fazendo epsilon->0 e maximizando, obtemos

    A_k >= max(0, [ell A_ell - (ell-k) M]/k).

Não depende de número finito de planos, nem de dimensão da ação. Vale no horizonte infinito descontado para M=L_max/(1-beta). A desigualdade pode ser zero quando o risco global é pequeno; não contradiz a impossibilidade multiplicativa. É ótima no universo de jogos de perda limitada arbitrários: para cada k-subconjunto, uma ação tem perda 0 nele e M fora dele. Então A_k=0 e A_ell=(1-k/ell)M por prior uniforme e mistura uniforme. Não se reivindica sharpness para a subclasse de perdas absolutas e kernels de aquisição. A mistura de ótimos de subfamílias pode violar orçamentos específicos dos cenários excluídos; portanto o Core não aplica essa lei a restrições isoladas de custo esperado.

## 5. Lei de saturação por dimensão efetiva (Helly)

Se a classe de políticas (ou a imagem de seus vetores de risco e custo) é convexa e tem dimensão afim d_eff, então A_{min(n,d_eff+1)}=A_n, inclusive em presença de restrições convexas de custo por cenário e valores estendidos +infinito. Para qualquer tau<A_n, a família de conjuntos convexos definidos pelas restrições R_i<=tau e, se presentes, C_i<=B_i, não tem interseção. Helly garante uma subfamília de <=d_eff+1 conjuntos sem interseção, portanto seu valor é >=tau. Passando ao supremo em tau prova-se a igualdade; o mesmo argumento vale para A_n=infinito. A ausência de políticas estruturalmente admissíveis implica inviabilidade em todas as ordens. Não se exige que o ínfimo seja atingido para o argumento com tau estritamente inferior.

No modelo finito, a dimensão do politopo de realização da árvore é a soma de (# escolhas locais - 1) sobre os nós admissíveis, contando estimativas nos alvos distintos e aquisições. Os pesos são não negativos e obedecem conservação; existe um ponto que dá peso estritamente positivo a todas as escolhas. As equações de conservação são independentes, com uma nova soma por nó, de modo que a dimensão declarada é exata para a representação. A dimensão efetiva da imagem pode ser menor. Para calculá-la, propaga-se o envoltório afim dos vetores de risco/custo condicionais em cada nó. Uma ação combina transformações lineares dos envoltórios dos filhos por soma de Minkowski, somando o custo. A união de escolhas adiciona diferenças entre seus vetores de referência; a mistura convexa não altera o envoltório afim. No final, multiplica-se pelas distribuições iniciais. O posto é calculado por eliminação racional. Para perda absoluta, restringir estimativas aos alvos e admitir mistura é suficiente para reproduzir todos os vetores de risco com estimativas no intervalo dos alvos (interpolação linear entre alvos consecutivos); estimativas fora do intervalo são dominadas.

No horizonte infinito, o posto efetivo exato não é calculado: o programa usa limites superiores dados pelo posto da matriz inicial I, ou duas vezes esse posto se risco e custo forem ambos necessários.

## 6. Lei de saturação por posto das distribuições iniciais

No contrato MOBS de processo compartilhado, R_i(pi)=sum_x I_ix r_x(pi). Se não há restrições adicionais de custo por cenário, o risco é limitado e misturas privadas são permitidas, então

    A_rank(I) = A_n.

De fato, a imagem convexa e limitada dos vetores de risco pode ser fechada sem alterar o ínfimo de uma função contínua. O teorema minimax em dimensão finita produz um prior ótimo lambda, cujo valor de Bayes depende apenas da distribuição inicial misturada lambda^T I. Pelo teorema de Carathéodory, essa distribuição é combinação convexa de no máximo rank(I) linhas de I: a dimensão afim das linhas estocásticas é rank(I)-1. Portanto um prior de suporte <=rank(I) preserva o valor. O argumento vale mesmo para horizonte infinito descontado e políticas de memória arbitrária. Exige que o processo/alvos/escalas sejam compartilhados e que os cenários diferenciem-se exclusivamente pela distribuição inicial.

Para problemas finitos com custo esperado, dualidade LP e a mesma compressão dão ordem <=rank(I)+rank([I B]) para valor finito, limitada também por n e Helly. Os multiplicadores mu>=0 preservam sum_i mu_i I_i e sum_i mu_i B_i: Carathéodory cônico no espaço das linhas aumentadas permite suporte <=rank([I B]). Para inviabilidade, basta o segundo suporte, por dualidade do problema de violação mínima (ou inviabilidade estrutural em ordem 1). Não se reivindica essa cota dual para custo esperado infinito sem condições adicionais; aplica-se Helly usando dimensão superior. Entretanto, para todo certificado dual existente, inclusive truncado de horizonte infinito, a compressão de pesos preserva seu próprio limite inferior. O verificador elimina dependências lineares racionais e confirma a igualdade das massas, misturas e orçamento ponderado; transfere a cota ao suporte obtido.

## 7. Implementação e limites

`mobs.cardinal_law.cardinal_law(model)` gera o perfil completo da versão anterior e um relatório adicional. O verificador `verify_cardinal_law.py` não importa o solver. Enumera planos estruturais completos na árvore finita, computa massas terminais por cenário e estado, decompõe a perda absoluta por pares de átomos de pesos iguais e alvos extremos, verifica o valor por mediana ponderada, calcula acoplamento-produto por união de conjuntos, confere as desigualdades para todas as subfamílias e as compara com limites superiores primalmente certificados. A enumeração de planos é limitada a 128; acima disso as cotas universais, contagem estrutural, posto e Helly continuam disponíveis. A redução de paradas opcionais ocorre apenas em árvores de estado fixo com penalização gamma=0, quando uma continuação admissível pode ignorar a informação adicional e manter o mesmo alvo. A árvore original continua sendo usada no problema de referência. O número de planos pode contar escolhas em históricos de probabilidade zero, de modo que q é um tamanho de menu válido, não necessariamente mínimo. As perdas vetoriais são cobertas pelo teorema sob as hipóteses da seção 2, mas não pelo novo código de decomposição, que é escalar. Não há lei multiplicativa para menu infinito arbitrário. O módulo calcula 2^n-1 subproblemas (n<=8) para controle cruzado, não promete algoritmo subexponencial. O acoplamento-produto é uma escolha verificável, não ótimo entre todos os acoplamentos. Níveis refinados incorporam limites de todas as leis, compressões e igualdade de saturação. A contagem de certificados inclui subproblemas já conhecidos reexecutados; não mede experimentos independentes.

```python
from mobs.cardinal_law import cardinal_law
from mobs.profile_benchmark import collision
from mobs.verify import verify_job
r=verify_job(cardinal_law(dict(kind='dynamic',tree=collision(6),g=[0,1]*3,budget=1)))
print(r['plan_count'],r['refined_critical_order']) # 3, [6,6]
```

A prova usa ferramentas clássicas (minimax, Helly, Carathéodory, decomposição balanceada). A prioridade bibliográfica das combinações e constantes não foi estabelecida. A formalização Lean e a reprodução por pesquisadores externos seguem pendentes.

## 8. Resultados reproduzidos

14 novos trabalhos, 386 registros (371 igualdades, 14 intervalos e uma prova dual de inviabilidade), 166 pares de ordens, 362 testemunhas por união e 43 comparações nas quais a cota acoplada excedeu a uniforme. Os 155 trabalhos anteriores e relatórios são idênticos aos da versão 1.6.4. O total é 169 trabalhos, 2.369 registros, dos quais 2.341 exatos; 246 testes automatizados. Os registros novos incluem subproblemas reexecutados de controles conhecidos.

A compressão foi verificada em 386 certificados, sem redução estrita natural nesses priors/multiplicadores já esparsos. Um teste separado substitui o prior do controle de seis cenários por um prior uniforme de suporte seis, revalida Bellman em aritmética racional e comprime o prior para no máximo dois cenários sem perder a cota 1/2. O exemplo de horizonte infinito com quatro distribuições iniciais tem risco global em [3/4,1], mas ordem crítica refinada [2,2], contra [2,4] no perfil anterior.
