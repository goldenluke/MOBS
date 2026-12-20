# Estimação de POMDPs sem família paramétrica restrita

MOBS Core 1.6.23 — extensão matemática e computacional. Todos os controles são sintéticos. "Irrestrita" designa as probabilidades livres de um kernel conjunto finito, não um algoritmo universal de identificação para processos arbitrários.

## 1. Contrato do modelo e do experimento

Sejam X={0,...,n-1}, A e O alfabetos finitos conhecidos. A distribuição inicial μ e todas as linhas M_a(x;o,y) são variáveis não negativas com soma 1. Um POMDP com transição T_a(x,y) e emissão E_a(y,o) está contido pela fatoração M_a(x;o,y)=T_a(x,y)E_a(y,o). O contrato não exige essa fatoração; admite dependência conjunta de x,a,o,y. A dimensão livre, quando μ é desconhecida, é n-1+|A|n(n|O|-1). Se μ é conhecida, subtraia n-1.

Um episódio registra somente pares (ação, observação). O estado inicial de cada episódio é amostrado da mesma lei μ, independentemente do passado condicionalmente ao reinício; dentro dele, o processo é Markoviano homogêneo e M persiste. As ações são escolhidas por regra previsível comum aos modelos, podendo depender de observações anteriores e aleatorização externa independente. Reinícios e paradas também devem ser previsíveis com respeito à informação observada; não se admite seleção oculta de episódios. A verossimilhança condicional dos resultados é o produto das probabilidades calculadas para as ações registradas. Os fatores da política de ação, quando há aleatorização, cancelam nas razões de verossimilhança. Não se assume que observações sucessivas sejam iid. Se recompensas observadas constituírem informação, devem ser incorporadas ao alfabeto observacional; recompensas latentes desconhecidas não são estimadas por este módulo.

Formato de `model`: `n_states`, `actions`, `observations`, `initial`, `rows`. Para a ação de índice i e estado x, `rows[i*n+x][j*n+y]` é a probabilidade do resultado de índice j e próximo estado y. Todos os dados certificados são inteiros, frações ou strings racionais. O modelo ajustado é uma proposta, não a identificação do modelo verdadeiro. `as_active_model` converte para o contrato dos catálogos do núcleo, sem substituir a região de confiança por um ponto.

## 2. Verossimilhança e EM

Escreva B_{a,o}[x,y]=M_a(x;o,y). A massa direta é w_t=μ B_1...B_t e L_t=w_t 1. A verossimilhança do log é o produto das verossimilhanças dos episódios. A crença final é w_T/L_T para o último episódio, não uma reinicialização artificial.

A etapa E calcula P(X_t=x,X_{t+1}=y | h) proporcional a f_t(x) M_{a_t}(x;o_{t+1},y) b_{t+1}(y), em que f e b são as mensagens direta e reversa. As contagens esperadas são agregadas por ação, estado, observação e destino. A etapa M normaliza cada linha de contagens e, se livre, a distribuição inicial esperada. A otimização numérica usa escalas por etapa para evitar underflow; linhas não visitadas são preservadas. Múltiplos reinícios e quantização racional por maiores restos produzem candidatos estocásticos exatos. A quantização pode reduzir a verossimilhança; somente a avaliação racional decide se um candidato melhora o incumbente. Não se promete convergência global de EM.

## 3. Certificação global por caixas e simplexos

**Teorema 1 (cobertura).** Se uma caixa contém um conjunto de linhas estocásticas, cada restrição de coordenada pode ser estreitada por l'_j=max(l_j,1-Σ_{i≠j}u_i), u'_j=min(u_j,1-Σ_{i≠j}l_i). Se Σl>1 ou Σu<1, a caixa é vazia. Dividir uma coordenada pelo ponto médio e intersectar ambos os filhos com as restrições preserva todos os modelos admissíveis. Prova: segue de 1-p_j=Σ_{i≠j}p_i; a união das metades é a caixa pai. Indução sobre a sequência de divisões prova a cobertura final. O verificador reconstrói a árvore a partir do simplex inteiro, não aceita uma lista arbitrária de caixas.

**Teorema 2 (envelope da verossimilhança).** Para w_t em [l,u] e entradas do kernel em [L,U], a massa de destino está em [Σ_x l_x L_{xy}, Σ_x u_x U_{xy}]. A massa total também está limitada pela massa anterior multiplicada pelo menor/maior limite de probabilidade do símbolo escolhido, obtido pela normalização de cada linha. A interseção desses limites é válida. Prova por indução e não negatividade. Para episódios, multiplicar intervalos não negativos preserva a cobertura, inclusive para cada prefixo do log. Assim, o máximo das cotas superiores das folhas é uma cota global, enquanto a avaliação de qualquer candidato estocástico é uma cota inferior. O verificador utiliza Fraction e não executa EM.

**Teorema 3 (cota por leis observáveis).** Para cada sequência fixa de ações a, agrupe os episódios com essa sequência e conte cada palavra de observações o. As probabilidades p_o=P_M(o|do(a)) somam 1 sobre todas as palavras, logo as observadas satisfazem Σp_o≤1. Se p_o∈[l_o,u_o], o produto dos fatores do grupo é limitado por

    max ∏ p_o^{c_o}, sujeito a l_o≤p_o≤u_o, Σp_o≤1.

Se Σu≤1, p=u é ótimo. Caso contrário, para contagens positivas, a concavidade de Σ c_o log p_o e as condições KKT dão p_o=clip(c_o t,l_o,u_o) para algum t≥0 com Σp_o=1. A solução é linear por partes em t; os pontos de quebra l_o/c_o, u_o/c_o são racionais. A busca por segmentos e a interpolação são exatas. Se algum u_o=0 com c_o>0, o produto é zero. O produto das cotas dos grupos limita a verossimilhança total. Não se confunde a lei intervencional de palavra fixa com a distribuição de observações condicionada à seleção adaptativa da sequência de ações: a desigualdade algébrica aplica-se aos fatores do log, sem condicionar a seleção. No caso de um estado, cada ação possui uma distribuição categórica livre e a MLE exata é sua frequência empírica.

A cota global é o menor limite disponível para cada caixa. O algoritmo prioriza caixas com maiores limites superiores durante a otimização, e depois refina caixas de confiança. Todas as folhas permanecem para a inferência estatística, inclusive as que não podem superar a MLE incumbente. Uma malha que se torne uniformemente fina fornece convergência do limite intervalar de verossimilhança por continuidade em um compacto; isso não garante fechamento exato nem uma taxa útil em alta dimensão. O orçamento de subdivisões é finito. O verificador reproduz os limites sem confiar nas prioridades ou nas alegações do solucionador.

## 4. Confiança sequencial e estimativa do estado

A referência Q é fixada como algoritmo antes de examinar o log: mistura equiponderada de duas leis preditivas. A primeira produz observações iid uniformes. A segunda é um preditor categórico de Krichevsky–Trofimov (KT) com contexto (ação corrente, observação anterior ou marcador de reinício); seus contadores acumulam entre episódios. Para uma categoria o, usa (2c_o+1)/(2Σc+|O|). As duas componentes são leis normalizadas em todos os históricos; a mistura é feita nas probabilidades de prefixo, não misturando ingenuamente as probabilidades condicionais sem atualizar pesos. Não se ajusta uma referência retrospectivamente e a trata como previamente fixada.

**Teorema 4 (cobertura anytime).** Defina C_T={M: L_t(M)≥α Q_t para todo prefixo t≤T}. Sob o modelo verdadeiro M*, Q_t/L_t(M*) é um supermartingale não negativo de valor inicial 1 no suporte verdadeiro (a massa de Q fora desse suporte pode ser perdida). A prova usa a normalização das distribuições condicionais de Q e o cancelamento dos fatores da política de ação. Pela desigualdade de Ville, P(M*∈C_T para todo T)≥1-α. A cobertura é simultânea em T, inclusive sob parada previsível. O código exclui uma caixa somente se algum prefixo tiver cota superior estritamente inferior a αQ_t. A união remanescente é uma cobertura externa, não a própria região de confiança. Um conjunto de confiança vazio pode ser certificado; isso não prova ausência de todo modelo compatível fora do contrato.

A distribuição posterior é w/L. Para uma consulta futura com sequência fixa de ações e palavra de observações, a probabilidade condicional é w B_1...B_s 1/L. O verificador usa razão de intervalos não negativos e intersecta com avaliação direta a partir da caixa de crenças; a verossimilhança do episódio final é pelo menos αQ_T em todo modelo de confiança (o produto dos fatores anteriores é ≤1). Para episódio final vazio usa μ e denominador 1. A cota de razão é [l_N/u_L, min(1,u_N/l_L)] quando l_L>0 e [0,1] nos casos necessários de denominador zero. Os envelopes sobre todas as caixas remanescentes são simultaneamente válidos sob o evento de cobertura. São limites externos possivelmente largos; não são intervalos de confiança separados calculados após seleção de um único ponto.

## 5. Ordem desconhecida

`pomdp_order_scan` resolve uma união finita de classes completas de tamanhos diferentes, com mesma referência e log. O máximo das cotas inferiores e o máximo das cotas superiores certificam a máxima verossimilhança sobre a união. Um tamanho é excluído somente quando sua região de confiança é comprovadamente vazia. As previsões utilizam o envelope sobre todas as classes não excluídas. Se o tamanho verdadeiro está na união, a cobertura é ao menos 1-α (não é necessário multiplicar α pelo número de classes: o evento para o verdadeiro M já é simultâneo). Um tamanho não excluído não é confirmado. O ajuste perfeito de um tamanho não prova que ele seja a dimensão verdadeira. Aumentar o número de estados pode preservar exatamente a mesma lei observável.

## 6. Equivalência observacional e posto preditivo

Sejam M,N dois kernels, eventualmente de tamanhos diferentes. Para o alfabeto de pares (a,o), forme D_{a,o}=diag(B^M_{a,o},B^N_{a,o}), u=(μ_M,-μ_N), e vetor final 1. A diferença das probabilidades de uma palavra w é uD_w1.

**Teorema 5 (equivalência finita).** Se uD_w1=0 para todas as palavras de comprimento até n_M+n_N-1, a igualdade vale para todas as palavras finitas. Prova: o espaço gerado pelos vetores uD_w de comprimento até t é crescente; após estabilizar, é invariante por cada D_{a,o}. Inicia com dimensão 1 e tem dimensão ≤n_M+n_N. Logo estabiliza até t=n_M+n_N-1 (ou já ocupa o espaço todo). A igualdade com o vetor final sobre uma base implica a igualdade em toda a órbita. A rotina de base incremental produz uma palavra distintiva de comprimento limitado quando existe, sem enumerar todas as palavras. Todas as operações são racionais. A igualdade de palavras implica igualdade das distribuições de históricos sob toda política adaptativa comum, pois as probabilidades de ações condicionais ao mesmo histórico são as mesmas. Para políticas aleatorizadas, condicione a aleatorização externa e integre. Vale também para limites de eventos mensuráveis de históricos infinitos.

**Teorema 6 (posto de Hankel).** A matriz infinita H_{u,v}=P(uv) fatoriza como (μB_u)(B_v1). Calcule bases R e S dos espaços alcançável e observável por fechamento sob os operadores B. O posto da matriz finita de produtos R S é o posto de Hankel. Prova: cada linha e coluna infinita está no span das bases; a submatriz selecionada atinge o posto. Ele é a dimensão mínima de uma realização linear e uma cota inferior do número de estados de qualquer realização estocástica. Não se afirma que o posto seja sempre o mínimo estocástico, pois uma realização linear pode possuir entradas negativas. Tampouco se estima o posto verdadeiro diretamente de uma amostra finita: `predictive_rank` recebe um modelo exato.

**Teorema 7 (obstrução de identificação).** Se M e N são observacionalmente equivalentes e um funcional escalar g toma valores distintos, para qualquer estimador a (inclusive aleatorizado), E_M|a-g(M)|+E_N|a-g(N)|≥|g(M)-g(N)|. Prova: a lei de a é comum, e vale a desigualdade triangular ponto a ponto. O risco minimax sobre o par é exatamente metade da diferença, alcançado pelo ponto médio constante. Em uma classe inteira de equivalência, é metade da amplitude do funcional. A maior amplitude das classes produz a cota cardinal [0,Δ/2,...,Δ/2] para uma coleção de modelos, não necessariamente o perfil global exato se houver classes distintas. O funcional médio de autotransição é invariante sob permutação dos estados de mesma dimensão, mas não sob equivalência observacional geral. Kernels identidade e alternante com emissão cega têm valores 1 e 0 e mesma lei observável, de modo que o erro 1/2 é inevitável em todo horizonte. Estado oculto com rótulo arbitrário é ainda menos identificável. A duplicação de estados inobserváveis impede identificação do número verdadeiro de estados sem hipóteses adicionais.

## 7. Recuperabilidade de probabilidades condicionais

O alvo é um vetor de probabilidades preditivas (consultas intervencionais) ou a crença corrente em um conjunto de modelos de confiança após o log. Não é a perda de classificação do estado realizado. Para as crenças, exige-se semântica comum dos rótulos; na ausência de alinhamento, a incerteza por permutação faz parte do problema. O objetivo é minimizar o pior erro L∞, sem aquisição adicional.

**Teorema 8 (centro Chebyshev).** Para um conjunto não vazio de vetores em [0,1]^m, sejam l_i, u_i seus ínfimos e supremos coordenados. Para ações no cubo o raio é R=max_i(u_i-l_i)/2 e o centro é (l+u)/2. Prova: sup_z max_i|a_i-z_i|=max_i max(a_i-l_i,u_i-a_i), e os intervalos de escolha de a_i são independentes. Para ações no simplex, a escolha tem de satisfazer

    max(0,u_i-R) ≤ a_i ≤ min(1,l_i+R), Σ a_i=1.

A condição é que cada intervalo seja não vazio e que a soma dos limites inferiores não exceda 1 e a soma dos superiores seja pelo menos 1. Ordene u_i decrescentemente como H, e 1-l_i como K. O raio exato é o máximo entre

    max_i (u_i-l_i)/2,
    max_{j=1..m} (Σ_{i≤j}H_i-1)/j,
    max_{j=1..m} (Σ_{i≤j}K_i-(m-1))/j.

Isso decorre de Σ max(0,u_i-R)=max_S(Σ_{i∈S}u_i-|S|R), e da transformação análoga para os limites superiores. A distribuição do slack fornece um centro racional. No caso de m estados completamente indistinguíveis com todas as distribuições admissíveis, o raio é 1-1/m, não 1/2 em geral. Para três estados vale 2/3.

`pomdp_recovery` calcula uma cota inferior usando modelos testemunhas cuja inclusão em C_T é verificada exatamente, e uma superior usando os envelopes externos de `fit_pomdp`. O centro externo é uma decisão admissível para todo modelo de confiança. Se ambas coincidem e a não vacuidade é testemunhada, o raio está certificado exatamente. Sem testemunhas, a não vacuidade não é presumida. Para consultas de probabilidades individuais usa o cubo, não força somar 1 porque as consultas podem ter horizontes diferentes ou não formar uma partição. Para a crença usa o simplex. O programa propõe testemunhas por pontos racionais das caixas e pequenos controles de fronteira; não alega otimizar todas as testemunhas contínuas. Os limites podem ser refinados com mais subdivisões ou testemunhas admissíveis.

## 8. Controles e execução

```python
from mobs.pomdp import fit_pomdp, pomdp_recovery, pomdp_order_scan, pomdp_model_analysis
from mobs.pomdp_benchmark import blind
from mobs.verify import verify_job
j = fit_pomdp(1, ['a'], ['0','1'], [[['a','0']]*3+[['a','1']]],
              queries=[[['a','0']]], splits=64)
print(verify_job(j)['bounds'])  # 27/256, 27/256
print(verify_job(pomdp_recovery(j))['recovery'])
e = pomdp_model_analysis([blind(), blind(True)],
      target={'kind':'mean_self_transition','action':'a'})
print(verify_job(e)['cardinal_lower'])  # 0, 1/2
```

Controle de três palavras 00, 01, 11 com contagem 1 cada: a cota por grupos é 1/27. O modelo explícito μ=(1,0), M_a(0;0,0)=1/2, M_a(0;0,1)=1/6, M_a(0;1,1)=1/3, M_a(1;1,1)=1 (resto zero) gera exatamente essas três palavras com probabilidade 1/3, logo fecha o ótimo global. A estimação sem essa testemunha produz candidato próximo do ótimo, mas o certificado permanece intervalar. O controle de ordem alternante rejeita um estado no log especificado; não prova unicidade de dois estados. A referência KT foi definida antes do log, não otimizada para cada hipótese. Um controle com no-data demonstra raio preditivo e posterior exato 1/2 para dois estados.

```bash
python -m unittest discover -s tests -p test_pomdp.py -v
python -m mobs run examples/pomdp.json --out pomdp_result.json
python -S -m mobs.verify pomdp_result.json
```

## 9. Limites e interpretação

Até 12 estados, 8 ações, 8 observações, 2048 entradas incluindo a distribuição inicial, 128 episódios, 256 pares registrados, 32 consultas, 4096 subdivisões e limite adicional de trabalho estimado. A união de ordens admite até oito tamanhos. O custo cresce exponencialmente na dimensão do produto de simplexos no pior caso; não há promessa de fechamento exato, de consistência sem identificabilidade/exploração, nem de uma solução para POMDPs de cardinalidade ilimitada ou estado contínuo. Os modelos são homogêneos e persistentes. A inferência de recompensas não observadas, estimação sob mudanças não estacionárias, exploração ótima sobre a região irrestrita, realização estocástica mínima a partir de dados e regret permanecem pendentes. As garantias são condicionadas ao contrato de coleta e à classe de modelos, não validação científica empírica. O verificador compartilha os contratos racionais de avaliação, sem o otimizador numérico; testes exaustivos e controles analíticos complementam essa separação. Revisão externa e formalização Lean não realizadas.

## 10. Contexto bibliográfico (sem reivindicação de prioridade)

- Thon e Jaeger, *Links Between Multiplicity Automata, Observable Operator Models and Predictive State Representations*, JMLR 16 (2015), 103–147. https://jmlr.org/papers/v16/thon15a.html
- Jaeger, *Observable operator models for discrete stochastic time series*, Neural Computation (2000), DOI 10.1162/089976600300015411.
- Dempster, Laird e Rubin, *Maximum Likelihood from Incomplete Data via the EM Algorithm*, JRSS B (1977).
- Tzeng, *A Polynomial-Time Algorithm for the Equivalence of Probabilistic Automata*, SIAM J. Comput. (1992).
- Ville, *Étude critique de la notion de collectif* (1939).

Os instrumentos EM, equivalência linear, posto preditivo, KT e supermartingales são clássicos. A contribuição desta extensão é a integração dos certificados ao núcleo MOBS, com as cotas de recuperabilidade e os controles descritos, e não uma alegação de prioridade de cada resultado.
