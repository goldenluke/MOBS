# Estimação de POMDPs não estacionários com kernels completos

MOBS Core 1.6.28 — extensão matemática e computacional independente de domínio.

## 1. Contrato e escopo

Para horizonte finito H, estado físico X_t em {1,...,n}, ação a e observação o,
considera-se M_{t,a}(x;o,y) = P(O_{t+1}=o,X_{t+1}=y | X_t=x,A_t=a).
Cada linha conjunta pertence ao simplex de n|O| resultados. Não se exige uma
fatoração emissão/transição, catálogo discreto ou família paramétrica de baixa
dimensão. O relógio é conhecido, os kernels são exógenos e fixados antes da
coleta, e as ações são escolhidas previsivelmente com base no histórico público.
A distribuição inicial comum pode ser conhecida ou desconhecida. Episódios
reinicializam o estado nessa distribuição; `starts` permite deslocar seu relógio.
Um histórico contínuo deve ser fornecido como um único episódio, não como vários
segmentos artificialmente reinicializados. Diferentes episódios com o mesmo
relógio representam novas realizações do mesmo caminho de kernels, não novas
trajetórias paramétricas desconhecidas. Não se pressupõe independência das ações;
condicionalmente ao histórico, sua regra de seleção é a mesma sob os modelos.

A dimensão ambiente da classe livre é

    d = (n-1) + H |A| n (n |O|-1).

O primeiro termo desaparece se a distribuição inicial é conhecida. Com K
classes de compartilhamento temporal, H é substituído por K. As restrições
`blocks` especificam igualdades entre kernels; rótulos iguais compartilham as
mesmas linhas, inclusive se não contíguos. O orçamento opcional é

    V(M) = sum_{t=1}^{H-1} max_{a,x} TV(M_{t,a}(x),M_{t-1,a}(x)) <= V.

V=0 equivale à estacionariedade no sistema de coordenadas físico escolhido.
O campo `parameter_dimension` mede a dimensão ambiente, `effective_dimension`
remove o compartilhamento forçado por V=0; não é o posto preditivo ou a dimensão
identificável. A classe é compacta e não vazia (inclui um kernel uniforme).

## 2. Teorema 1: verossimilhança e existência

Escreva M_{t,a,o} para a matriz n por n selecionando a observação. Para episódio
iniciado no relógio s, w=(a_j,o_j)_{j=0}^{L-1}, a massa não normalizada é

    f_j = mu M_{s,a_0,o_0} ... M_{s+j-1,a_{j-1},o_{j-1}},
    L_M(w;s) = f_L 1.

A fórmula segue da marginalização do estado oculto e da propriedade condicional
do kernel. Para episódios reinicializados, a verossimilhança condicional às
regras de seleção de ações é o produto das probabilidades dos históricos
registrados, omitidos fatores de escolha de ação comuns aos modelos. Não se
condiciona retrospectivamente a uma sequência adaptativa de ações como se ela
fosse sorteada independentemente das observações. O produto é polinomial e
contínuo nos parâmetros. Logo atinge um máximo na classe compacta. Um histórico
isolado pode ter verossimilhança máxima 1 sem identificar qualquer transição
não visitada. O EM utilizado no código é somente proponente de candidatos.

O EM utiliza recursões forward-backward com escala por observação e acumula as
contagens esperadas de transições para cada bloco, ação, estado, observação e
próximo estado. A atualização de linha normaliza as contagens. Linhas sem
contagens mantêm a proposta anterior. Com restrição de deriva, a proposta não é
um EM restrito ótimo: pode ser corrigida pela combinação convexa com uma âncora
estacionária uniforme. Se v=V(M)>V, lambda=V/v e M'=lambda M+(1-lambda)M0,
então V(M')=lambda v=V, pela homogeneidade da norma em diferenças de linhas.
Todas as propostas são reconstruídas e avaliadas como números racionais.

## 3. Teorema 2: cobertura global e poda de deriva

Cada região B representa um produto de simplexos intersectado com intervalos
[l_{r,j},u_{r,j}]. A normalização permite apertar cada intervalo:

    l'_j = max(l_j, 1-sum_{i!=j} u_i),
    u'_j = min(u_j, 1-sum_{i!=j} l_i).

Bissecção de uma coordenada cobre o pai por dois filhos fechados. Um filho
somente é descartado quando uma linha é inviável ou quando uma cota inferior
de deriva excede o orçamento. Para duas linhas p,q em intervalos distintos,

    TV(p,q) >= max(sum_j (l_pj-u_qj)_+, sum_j(l_qj-u_pj)_+).

Isso decorre de TV(p,q)=sum_j(p_j-q_j)_+=sum_j(q_j-p_j)_+.
Somando os máximos por etapa resulta uma cota de V(M). Uma cota superior usa
min(1, 1/2 sum_j max(|l_pj-u_qj|,|u_pj-l_qj|)); linhas compartilhadas têm
distância zero. Para V=0, a interseção dos intervalos de todas as cópias de uma
linha é propagada antes da próxima divisão. A poda não precisa demonstrar que
cada caixa sobrevivente é factível; basta nunca perder modelos factíveis.

Por não negatividade, os produtos das massas e das entradas dos kernels podem
ser limitados por produtos intervalares. A normalização das linhas também
limita a probabilidade condicional de uma categoria, apertando os limites da
massa total. Para episódios com o mesmo relógio inicial e a mesma sequência
fixa de ações, as probabilidades das palavras observacionais somam um. Logo, a
maximização do produto das probabilidades observadas está limitada por
max prod_i p_i^{c_i}, com l_i<=p_i<=u_i e sum p_i<=1. A solução é obtida por
water filling racional p_i=clip(c_i*z,l_i,u_i), quando o teto de soma é ativo.
A desigualdade é algébrica e válida mesmo se as ações registradas forem
adaptativas; não afirma independência condicional retrospectiva.
Com n=1, acumulam-se contagens diretamente em cada bloco e ação, fornecendo
um limite mais forte e, sem restrição de deriva, o máximo exato pelas frequências
empíricas (linhas não observadas permanecem livres). Com V=0, acumulam-se
contagens de todos os instantes para cada ação.

O verificador reconstrói a cobertura inteira a partir da lista de bissecções.
Cada folha produz U_B; o candidato factível produz D. Então

    D <= sup_{M admissível} L(M) <= max_B U_B.

A cobertura não é podada com base na inferioridade da verossimilhança em
relação ao incumbente: ela é reutilizada para confiança. O procedimento é
correto a qualquer interrupção. Para uma sequência de coberturas em que o
maior diâmetro relevante tende a zero, a continuidade dos limites intervalares
e das restrições implica convergência da cota superior para o ótimo. Isso não
implica taxa de convergência ou que a heurística de seleção de caixas atinja
qualquer precisão desejada em seu limite de trabalho. A cota inferior depende
da qualidade das propostas. Não se promete convergência global do EM.

## 4. Teorema 3: confiança sequencial de toda a trajetória de kernels

O preditor de referência Q é fixado antes da coleta: mistura de peso 1/2 entre
um preditor uniforme e Krichevsky–Trofimov contextual (ação atual, observação
anterior ou marcador de reinicialização). Cada um é uma lei preditiva
normalizada, sem depender do kernel verdadeiro. Se L_t(M) é a verossimilhança
do prefixo e Q_t a correspondente massa de referência, então Q_t/L_t(M*) é
supermartingale não negativo sob o modelo verdadeiro M*, no seu suporte.
De fato, sua esperança condicional é a razão anterior multiplicada pela soma
das probabilidades da referência sobre observações de probabilidade verdadeira
positiva, no máximo um. Fatores de ações previsíveis comuns cancelam.
Pela desigualdade de Ville,

    P_{M*}(existe t: Q_t/L_t(M*) > 1/alpha) <= alpha.

Logo a região C_T = {M admissível: L_t(M)>=alpha Q_t para todos os prefixos}
contém simultaneamente o caminho verdadeiro com probabilidade >=1-alpha,
desde que ele pertença à classe fixada, inclusive seus orçamentos e relógio.
A cobertura é externa: só se exclui uma caixa se a cota superior de algum
prefixo é estritamente inferior a alpha Q_t. Uma caixa sobrevivente não prova
existência de modelo admissível dentro dela. `confidence_empty_certified` é
verdadeiro somente quando não resta caixa. Uma classe não excluída não deve ser
interpretada como verdadeira, nem como confirmação de quantidade de mudanças.

## 5. Teorema 4: filtragem, suavização e previsão temporal

Na última trajetória registrada, se f_j é a massa forward e b_j a massa
backward do sufixo, a probabilidade suavizada é

    P_M(X_{s+j}=x | w) = f_j(x)b_j(x)/L_M(w;s).

A filtragem terminal usa b_L=1. Uma previsão de palavra futura v usa o
produto das matrizes iniciando em s+L, não reinicializa mu nem utiliza
indevidamente o último kernel observado. Para cada caixa de confiança,
intervalos do numerador e denominador dão os limites da razão. Como a
verossimilhança de todos os episódios é <= a do último episódio, o último
prefixo de confiança também dá um piso alpha Q_T para o denominador, se o
último episódio não é vazio. Uma previsão é igualmente limitada usando o
intervalo da distribuição posterior como condição inicial, intersectando as
cotas. Os envelopes externos englobam os valores de todos os modelos
admissíveis. Sem observações de tempos futuros ou restrição de deriva, não
existe motivo para extrapolar um kernel estimado no passado.

A recuperação minimax L-infinito da distribuição corrente exige estimativa no
simplex (centro de intervalos de coordenadas sujeito à soma um). O módulo
reutiliza `center_box` da versão 1.6.23. Envelopes internos de testemunhas
factíveis e externos da cobertura dão D<=R*<=U. Para previsões de eventos e
variação normalizada V(M)/max(1,H-1), o centro é no cubo. Valores exatos exigem
testemunhas e igualdade dos limites. Os rótulos ocultos são coordenadas
especificadas pelo contrato, não estados físicos identificados pelos dados.

## 6. Teorema 5: união sobre instantes de mudança e ordem oculta

Para no máximo S mudanças de um kernel completo, a classe é a união dos
produtos de simplexos com blocos consecutivos delimitados por subconjuntos de
{1,...,H-1} de tamanho <=S. Há sum_{j=0}^S binom(H-1,j) partições candidatas.
Igualdade entre blocos adjacentes é permitida, logo o orçamento é 'até S', não
'exatamente S'. O verificador exige a lista completa das partições. O máximo
sobre a união fica entre o máximo dos limites inferiores e o máximo dos
superiores. Analogamente, um conjunto finito de números de estados admite
uma união de classes (sem agregação de coordenadas ocultas de dimensões
distintas). O mesmo Q e alpha são utilizados em todas as classes. A garantia
para a classe verdadeira não exige uma correção por número de classes: aplica-se
à razão referente ao modelo verdadeiro, não à união de eventos de exclusão de
modelos falsos. `not_excluded_partitions` e `not_excluded_orders` não são
estimativas pontuais, e não demonstram minimalidade da realização.

## 7. Teorema 6: equivalência observacional não estacionária

Para dois modelos de n estados, em cada tempo t forme D_{t,a,o}=diag(M^1,M^2).
Comece com u=(mu1,-mu2). Seja E_t o espaço gerado pelos vetores uD_{0,a,o}...
D_{t-1,a,o}. Se E_t 1=0 para cada t<=H, as probabilidades de todas as palavras
observacionais (e de todos os históricos sob regras adaptativas comuns) são
iguais. Reciprocamente, igualdade das probabilidades implica essa condição.
A prova segue por linearidade e, para ações adaptativas, pelo produto dos fatores
comuns da política. A base de cada camada tem dimensão <=2n. Propagar os vetores
de uma base por todos os pares ação-observação gera E_{t+1}. O algoritmo mantém
vetores de palavras reais como testemunhas, e retorna uma palavra distintiva
com probabilidades racionais se encontrar soma não nula. O número de extensões
lineares é O(H |A| |O| n), com operações matriciais e eliminação adicionais.
Não existe o limite estacionário de comprimento 2n-1: dois processos de um
estado podem coincidir até qualquer instante arbitrário e divergir no último.

Além disso, permutações P_t dos rótulos ocultos podem variar no tempo. Transforme
mu'=mu P_0 e M'_{t,a,o}=P_t^{-1} M_{t,a,o} P_{t+1}. Os fatores intermediários
cancelam e P_H 1=1, preservando todas as probabilidades observacionais. O valor
V(M) pode mudar sob essa transformação; portanto, o orçamento de deriva é
uma restrição substantiva em coordenadas físicas fixadas e não uma propriedade
intrínseca do comportamento observável. No controle cego, um processo estacionário
com persistência e outro com mudança para alternância têm V=0 e V=1, mas leis
observáveis idênticas. O risco minimax absoluto para estimar V nesse par é
|1-0|/2=1/2, por desigualdade triangular e estimador ponto médio. Nenhuma política
de aquisição elimina essa obstrução enquanto a equivalência se mantiver.

## 8. Teorema 7: impossibilidade de consistência apenas aumentando o relógio

Considere a subclasse de um estado, uma ação e observações Bernoulli, com
p_t independentes como coordenadas livres do espaço paramétrico [0,1]^H.
Em cada instante t há N_t repetições Bernoulli independentes, previamente
fixadas, e o objetivo é perda quadrática média H^{-1} sum (a_t-p_t)^2.
Então o risco minimax exato é

    R_H = (1/H) sum_{t=0}^{H-1} 1/[4(1+sqrt(N_t))^2].

Para N>0, escreva c=sqrt(N)/2. O estimador (K+c)/(N+2c), onde K é a contagem
observada, tem risco constante N/[4(N+sqrt(N))^2] = 1/[4(1+sqrt(N))^2],
pois Var(K)=Np(1-p) e o viés é c(1-2p)/(N+2c). É a média posterior sob
prior Beta(c,c), portanto também é ótimo de Bayes. Como o risco é constante,
seu valor de Bayes coincide com o risco minimax. Para N=0, a prior uniforme
sobre os extremos e a estimativa 1/2 dão 1/4. Com priors produto, dados de
outras coordenadas não melhoram o risco de Bayes de cada p_t; somar as cotas
inferiores demonstra a expressão, e aplicar o estimador coordenada a coordenada
atinge-a. O resultado é uma subclasse da estimação geral de kernels, não uma
taxa universal para classes com deriva ou compartilhamento.

Com uma observação por instante, R_H=1/16 para todo H. Logo não existe um
estimador uniformemente consistente para a trajetória completamente livre
apenas porque a duração da observação aumenta. É necessário aumentar a
replicação por instante, restringir a evolução, ou mudar o alvo para uma
quantidade agregada/preditiva que seja identificável. `temporal_bernoulli_rate`
calcula a expressão com raízes quadradas limitadas por inteiros via isqrt,
sem tolerância em ponto flutuante. Para N_t quadrados perfeitos o valor é racional
exato. O caso N=1 ilustra uma impossibilidade já no modelo mais simples.

## 9. APIs e reprodução

```python
from mobs.temporal_pomdp import fit_temporal_pomdp, temporal_pomdp_switch_scan
from mobs.verify import verify_job
E = [[['a','0'],['a','1']]] * 8
job = temporal_pomdp_switch_scan(1,['a'],['0','1'],2,E,1,splits=0)
print(verify_job(job)['not_excluded_partitions'])  # [[0,1]]
job = fit_temporal_pomdp(1,['a'],['0','1'],2,E[:1],variation='1/2',splits=128)
print(verify_job(job)['bounds'])  # [9/16,147/256]
```

Além das duas APIs, `temporal_pomdp_order_scan`, `temporal_pomdp_equivalence`,
`temporal_pomdp_recovery` e `temporal_bernoulli_rate` produzem jobs verificáveis.
`temporal_pomdp_recovery` aceita testemunhas adicionais, cada uma com `initial`
e `rows`, organizadas por bloco, ação, estado fonte; dentro de uma linha,
observação e próximo estado. A referência de confiança usa toda a coleta.

```sh
python -m mobs run examples/temporal_pomdp.json --out temporal_result.json
python -S -m mobs.verify temporal_result.json
python -S -m mobs.verify reference.json
python -m unittest discover -s tests -p test_temporal_pomdp.py -v
```

## 10. Limitações e referências

A implementação cobre horizonte até 32, até 12 estados, oito ações e oito
observações, 4096 entradas probabilísticas, 256 observações registradas e 4096
bissecções (com limites de trabalho adicionais). A busca de partições é
limitada a 64 partições e a busca de ordem a oito classes. A taxa analítica
aceita até 10000 instantes, 10^9 repetições por instante e até 64 valores
 distintos de contagem. O certificador de equivalência compara modelos de
mesma dimensão e contrato; a busca de ordem não resolve equivalência cruzada.
O método não trata dimensão oculta infinita, relógio desconhecido, mudança
de número de estados durante a trajetória, adversário causal endógeno na
inferência estatística, dependências entre episódios além das hipóteses
de reinicialização, nem minimização global de regret nessa classe. Não
há garantia de fechamento universal em limites finitos. A implementação
verifica aritmética e cobertura, não a adequação empírica do modelo. Os
controles são sintéticos; revisão matemática externa e prioridade científica
não foram estabelecidas. O uso de forward-backward, EM, equivalência linear,
confiança sequencial e minimax Bernoulli tem precedentes clássicos.

Referências de contexto (não alegação de prioridade):
- Rabiner, L. R. (1989), A tutorial on hidden Markov models and selected applications in speech recognition. Proceedings of the IEEE 77(2), 257–286. DOI 10.1109/5.18626.
- Liu, Y.; Culpepper, S. (2025), Designing Learning Intervention Studies: Identifiability of Heterogeneous Hidden Markov Models. Psychometrika. DOI 10.1017/psy.2025.10024.
- Howard, S. R. et al. (2021), Time-uniform, nonparametric, nonasymptotic confidence sequences. Annals of Statistics 49(2), 1055–1080. DOI 10.1214/20-AOS1991.
- Cole, D. J. (2019), Parameter redundancy and identifiability in hidden Markov models. METRON. DOI 10.1007/s40300-019-00156-3.
- Tzeng, W.-G. (1992), A polynomial-time algorithm for the equivalence of probabilistic automata. SIAM Journal on Computing 21(2), 216–227.

A contribuição desta extensão é a integração dessas ferramentas no contrato de
certificação do MOBS, juntamente com as obstruções de recuperação da deriva e
previsão. As demonstrações acima delimitam as garantias realmente utilizadas.
