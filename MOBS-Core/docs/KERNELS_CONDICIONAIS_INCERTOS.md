# MOBS 1.6.7 — Incerteza sobre kernels condicionais

## Contrato e semântica

O processo é uma árvore observável finita, com estados ocultos finitos, custos
racionais não negativos, alvos vetoriais e perdas convexas poliédricas
normalizadas. O kernel de uma ação no histórico h contém as probabilidades
conjuntas M(h,a,o)(x,x') de próximo estado e observação. A soma sobre o e x' é
um para cada linha x. A política é comportamental: distribuições de aquisição
ou parada/estimativa em cada histórico, sem acesso ao estado oculto nem à
identidade do kernel. A perda terminal é avaliada no estado no instante da
parada; gamma multiplica os custos acumulados. A restrição de custo esperado,
quando presente, é separada do objetivo e vale para cada distribuição inicial
E cada modelo adversarial. O orçamento rígido poda caminhos estruturais,
inclusive os de probabilidade zero. Os modelos compartilham a árvore,
alternativas de parada, ordem e número de resultados e custos. Apenas as
probabilidades podem variar. As coordenadas dos resultados correspondem às
mesmas observações entre modelos.

Três classes de ambiguidade:

* `fixed`: um dos modelos fornecidos permanece fixo durante toda a trajetória;
  a identidade do modelo pode ser inferida, mas não é fornecida à política.
  Misturas de modelos não aumentam o supremo de uma política fixada.
* `rectangular`: para cada (h,a,x), a linha conjunta pode ser escolhida
  independentemente no envoltório convexo das linhas correspondentes dos
  modelos fornecidos. O adversário conhece o estado oculto, histórico e ação
  escolhida, mas não a aleatorização futura. Esta hipótese é mais pessimista
  que a ambiguidade fixa e não impõe correlações globais entre as linhas.
* `tv`: uma árvore nominal e uma bola de variação total para cada linha
  conjunta (o,x'), de raio escalar ou vetor de raios por estado de origem.
  Os raios são reutilizados em todas as ações e histórias. Não há restrição
  de suporte além da não negatividade e normalização: um evento de
  probabilidade nominal zero pode adquirir massa.

Não se trata de estimativa estatística dos raios. As garantias são condicionais
à hipótese de que o kernel verdadeiro pertence à classe declarada.

## 1. Problema robusto

Para uma subfamília J de distribuições iniciais e classe de kernels U, defina

V_U(J) = inf_pi max_{i in J} sup_{M in U} E_i^{pi,M}[loss + gamma C],

com sup_{M in U} E_i^{pi,M}[C] <= B_i, se há orçamento esperado, e poda rígida
comum, quando especificada. O perfil A_k(U) é max_{0<|J|<=k} V_U(J).
Os cenários cardinais são as distribuições iniciais, NÃO os modelos adversariais.
A mesma classe U é mantida em cada subproblema. Por inclusão de restrições,
o perfil é não decrescente (com +infinito para inviabilidade). Se U1 está
contida em U2, o ótimo para U1 não excede o de U2; em particular nominal <=
fixo <= retangular para o catálogo correspondente. A diferença entre os
ótimos nominal e robusto é o preço da robustez, quando ambos são finitos.
Não se confunde essa diferença com a degradação de uma política fixada.

A redução de decodificadores da versão 1.6.6 permanece válida: a dominância
por misturas de vértices vale estado por estado, independentemente do kernel.
A política não precisa revelar sua aleatorização privada de recuperação ao
adversário; a estimativa terminal não altera o processo. Jensen permite usar
a média do decodificador terminal sem aumentar nenhuma perda esperada.

## 2. Oráculo retangular de avaliação exata

Para uma política p fixa, calcule de baixo para cima o vetor R_h(x) de pior
risco a partir do histórico h e estado x. Se p_h(d) é a massa de parada com
decodificador d e p_h(a) a de aquisição a, então

R_h(x) = sum_d p_h(d) loss_x(d)
       + sum_a p_h(a) [gamma c(h,a) +
         max_{q in U(h,a,x)} sum_{o,x'} q(o,x') R_{h,a,o}(x')].

O vetor de custo C_h obedece à mesma equação, com perda de parada zero e
custo imediato c(h,a). Cada máximo é atingido e pode ser escolhido
independentemente por linha, de modo que existe uma árvore adversarial que
atinge simultaneamente o pior valor para todos os estados iniciais, para
esse objetivo fixado. Isso segue por indução nas folhas e pela
retangularidade. Risco e custo têm oráculos distintos: não se pressupõe que
um mesmo adversário maximize ambos. A pior expectativa em cenário i é o
produto interno de sua distribuição inicial com o vetor na raiz.

Na classe fixa não se utiliza a maximização local: cada modelo inteiro é
avaliado e somente então se toma o máximo. Caso contrário, perder-se-iam
as correlações entre transições do mesmo modelo.

### 2.1. Bola de variação total

Para uma distribuição nominal p, continuação v, raio epsilon, queremos
max q.v sujeito a q>=0, sum q=1 e sum |q-p|/2<=epsilon.

O máximo pode ser construído transferindo massa de coordenadas com menor
v para coordenadas com maior v, até esgotar o raio ou não haver ganho.
Uma prova independente do limite superior: escreva q-p = u-w, u,w>=0,
sum u=sum w<=epsilon, w<=p. Então

(q-p).v <= sum_j w_j (max(v)-v_j).

O máximo desta última expressão é uma mochila fracionária que remove massa
nominal das menores coordenadas de v primeiro. Pode-se depositar toda a
massa removida das coordenadas não máximas nas coordenadas máximas; a
capacidade total de recepção é suficiente. Portanto, o limite é atingível.
O verificador calcula esse limite por uma rota distinta e confere a
admissibilidade e a igualdade do vetor construído pelo oráculo. Não usa
uma solução numérica de programação linear para a maximização por linha.

## 3. Geração de cortes e certificado global

Cada mestre finito W contido em U é uma relaxação do problema robusto.
Uma construção em blocos diagonais armazena o rótulo oculto do modelo:
transições não trocam de bloco e distribuições iniciais são replicadas por
modelo. Uma única política comportamental é usada em toda a árvore; os
rótulos não são observações. A forma de sequência do módulo `expected`
propõe uma política e um certificado dual de duas massas, checado por
Bellman racional. Logo D_W <= V_W <= V_U. Um certificado de inviabilidade
para W também prova inviabilidade para U.

Depois de resolver o mestre, o oráculo retangular ou TV avalia a política
em toda U. Se todos os orçamentos esperados são satisfeitos, a maior perda
esperada é um limite superior U_pi. Caso contrário, a política NÃO fornece
um limite superior para o problema restrito. Os kernels que maximizam risco
e, quando há orçamento, custo são acrescentados ao próximo mestre.
A política nominal também é testada como candidata. Não há obrigação de
declarar ótimo em caso de interrupção: D<=V_U<=U (ou U desconhecido).
Uma igualdade fecha o problema sobre toda a classe, incluindo o contínuo
de bolas TV. Uma prova positiva de inviabilidade do mestre basta para o
problema robusto. Sem prova de inviabilidade e sem política robustamente
factível, o resultado é `unresolved`.

Se os mestres fecham exatamente, sem limites artificiais de tamanho ou
iterações, a separação termina quando nenhuma violação pode acrescentar
um novo modelo. Há apenas um número finito de escolhas de linhas para o
catálogo retangular, e o oráculo TV determinístico também produz um conjunto
finito de linhas a partir das ordens possíveis de v e dos raios racionais.
Se uma política ótima do mestre é robustamente inviável ou tem risco
superior ao ótimo do mestre, pelo menos um dos modelos maximizadores ainda
não está no mestre. Isso não fornece um limite polinomial de iterações.
A implementação tem limites de tamanho e reconstrução racional; não se
promete fechamento de qualquer instância.

O certificado serializado contém nominal, catálogo final de testemunhas
adversariais, certificado mestre, política robustamente factível (ou nula).
O verificador reconstrói cada modelo, confere sua inclusão em U (para o
retangular, basta que seja uma escolha de vértices listados), recalcula o
limite inferior e avalia a política em toda a classe. O histórico completo
de iterações não faz parte da prova. O solucionador e o verificador
compartilham contratos racionais, mas o verificador não importa SciPy/NumPy.

## 4. Cota por acoplamento de trajetórias

Suponha que a variação total por linha em relação ao nominal seja no máximo
rho, que toda trajetória tenha comprimento no máximo H e que as políticas
sejam as mesmas nos dois modelos. Acople inicialmente os estados e use a
mesma aleatorização de política enquanto os históricos concordarem. A cada
transição coincidente, o acoplamento maximal falha com probabilidade no
máximo rho. Logo

TV(lei da trajetória nominal, lei da trajetória perturbada)
    <= eta = 1-(1-rho)^H.

O resultado também vale com parada antecipada (absorção artificial após
parar). Para uma perda total entre 0 e M e custo total entre 0 e Cmax,

|R_i^M(pi)-R_i^nom(pi)| <= M eta,
|C_i^M(pi)-C_i^nom(pi)| <= Cmax eta.

O MOBS calcula M como máxima perda terminal no menu finito mais gamma vezes
o maior custo estrutural, e Cmax como esse maior custo. Isso cobre uma
classe suficiente para otimização, pela redução poliédrica. Não é uma cota
para decodificadores reais arbitrariamente afastados dos alvos.

Sem orçamento esperado, as classes de políticas são comuns e
0 <= V_U-V_nom <= M eta. Com orçamento esperado, a diferença pode ser
infinita por inviabilidade robusta. Uma condição suficiente de factibilidade
robusta é que uma política nominal satisfaça C_i^nom <= B_i-Cmax eta para
todos os cenários. A implementação usa a avaliação adversarial exata,
normalmente mais informativa do que essa condição suficiente.

## 5. Controles

* Modelo fixo correlacionado: primeiro resultado revela o modelo b; o
  segundo revela x XOR b. Recuperação perfeita. Retangular: a natureza
  pode quebrar essa correlação, ocultando o estado; risco global 1/2.
* Observação perfeita binária, TV epsilon em [0,1/2]: risco global epsilon.
  A estimativa do resultado tem risco <= epsilon. Um canal binário simétrico
  de crossover epsilon está na bola e dá a cota de Bayes inferior epsilon.
* Transição binária p=1/4 observada antes, TV 1/8: 3/8 em vez de 1/4.
* Alvos (0,0),(1,1), L1 e TV 1/4: risco 1/2.
* Aquisição opcional de custo 1, orçamento esperado 1/2, TV 1/4:
  risco nominal 1/4, robusto 3/8. Mistura metade aquisição/metade parada;
  risco = (1/2)(1/4)+(1/2)(1/2). Prior uniforme e crossover certificado
  fornecem o limite inferior.
* Ramo oneroso de custo 1 nunca alcançado no nominal. TV 1/4 pode atribuir
  massa 1/4 ao ramo. Orçamento 1/8: inviabilidade com violação >=1/8.
  Orçamento 1/4: factível, no limite.
* Interrupção após uma rodada: [0,1/4] apesar da solução analítica conhecida.
* Poda estrutural impossível: não existe política, mesmo no nominal.

## 6. API, limites e reprodução

```
from mobs.conditional import conditional_robust
from mobs.conditional_benchmark import reveal
from mobs.verify import verify_job
r = conditional_robust([reveal()], [[0],[1]], ambiguity='tv',
                       radius='1/4', path_budget=1)
print(verify_job(r)['bounds'])
```

Por padrão, `profile=True` calcula todas as subfamílias (até oito cenários
iniciais). `profile=False` calcula somente o problema global (até 30
cenários iniciais, sujeito aos limites do mestre). Até 12 estados ocultos,
seis etapas, 2.000 nós por árvore, limites de redução poliédrica herdados,
32 modelos no mestre, 128 estados no espaço agregado, 256 linhas de
cenário agregadas, dois milhões de células de matrizes/realização e 32
rodadas de separação (padrão oito). Entradas que já excedem os limites
podem ser rejeitadas; novas testemunhas que excederiam os limites não são
acrescentadas. Nenhum resultado intervalar é declarado como exato.

A incerteza de horizonte infinito, conjuntos não retangulares contínuos,
ambiguidades que restringem correlações entre linhas além do catálogo fixo,
aprendizagem dos kernels, regiões de confiança estatísticas, risco de cauda,
estados contínuos e formalização Lean permanecem fora desta extensão.
As leis cardinais multiplicativas anteriores não são automaticamente
aplicadas aos problemas robustos; monotonicidade por inclusão e perfis
intervalares estão implementados. Os resultados são sintéticos, sem
validação externa nem alegação de prioridade bibliográfica.
