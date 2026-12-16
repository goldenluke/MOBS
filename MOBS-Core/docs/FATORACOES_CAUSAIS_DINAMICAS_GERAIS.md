# Fatorações causais dinâmicas gerais

MOBS Core 1.6.46 — especificação matemática, contratos e reprodução. Núcleo abstrato, independente de domínio. Esta extensão integra modelos causais estruturais discretos, processos latentes independentes, otimização polinomial e certificação minimax. Não reivindica prioridade sobre a teoria de SCMs, redes bayesianas dinâmicas, polinômios de Bernstein ou cadeias de Markov.

## 1. Modelo, independência e informação

Fixe um período L≥1. As fontes primitivas U^j, j=1,...,m, são processos mutuamente independentes **para cada valor fixo dos parâmetros**, com estado finito, distribuição inicial q_j e kernels K_{j,t mod L}. As linhas são vetores estocásticos fixos racionais ou referências a blocos de parâmetros θ_b∈Δ_{d_b}. Um mesmo bloco pode aparecer em diversos instantes, linhas e fontes. O compartilhamento de um parâmetro determinístico não equivale ao compartilhamento de um sorteio. A distribuição de um prefixo latente é

P_θ(u_{0:H-1}) = ∏_j q_{j,θ}(u_0^j) ∏_{t=0}^{H-2} K_{j,t mod L,θ}(u_t^j,u_{t+1}^j).

As dependências dentro de cada processo podem ser arbitrárias em um prefixo finito representável: uma fonte com estado igual à palavra completa sorteada em t=0, transições identidade e uma equação de leitura de fase realiza qualquer distribuição de palavra. O construtor `independent_path_source` utiliza exatamente essa representação; a extensão infinita repete a palavra, não representa automaticamente toda a classe de processos infinitos não Markovianos. O construtor `dynamic_response_node` gera tabelas de resposta compartilhadas, renovadas iid ou persistentes, podendo incluir pais endógenos contemporâneos ou defasados. Fontes primitivas são independentes, mas nós endógenos (observados ou latentes) podem ser dependentes. Redes dinâmicas de condicionais finitas podem ser representadas por nós determinísticos com fontes de tipos de resposta independentes; cada tabela de respostas pode representar um kernel condicional por meio de uma distribuição adequada sobre funções. Não se presume que diferentes kernels contrafactuais sejam identificados apenas por suas marginais.

Cada mundo w tem equações X_{t,n}^w=f_{n,t mod L}(U_t,X_{t,<n}^w,X_{t-1}^w). A ordem de nós é topológica dentro da fatia. A defasagem direta implementada é de uma etapa; maiores defasagens podem ser codificadas com nós de memória. Valores iniciais X_{-1,n} são constantes declaradas. A dependência inicial estocástica compartilhada pode ser representada pelas fontes U_0 e pelos nós da primeira fatia. A fase controla equações, transições de fontes e intervenções. A construção não admite ciclos contemporâneos, mas admite retroalimentação temporal. Para um mesmo caminho latente, cada mundo é avaliado determinística e separadamente, sem reamostragem de ruído.

Intervenções podem fixar um nó ou substituir sua equação por uma tabela determinística dependente de nós endógenos anteriores da mesma fatia ou da fatia anterior. O contrato não permite consultar diretamente fontes primitivas na intervenção de política; o usuário deve incluir apenas os nós endógenos que sua política tem autorização de observar. Não há síntese automática de todos os históricos possíveis nesse módulo. Um jogo sobre um menu de escores previamente compilados não é a síntese irrestrita de políticas de 1.6.44.

## 2. API e formato de dados

O objeto `graph` tem quatro campos:

- `period`: inteiro de 1 a 8.
- `parameters`: dicionário nome → dimensão de simplex. Os pontos são listas de vetores na ordem lexicográfica dos nomes. Uma referência de linha é o nome em string, não uma distribuição sorteada.
- `sources`: lista de `{name,size,initial,transitions}`. `initial` é vetor ou referência. `transitions[t][x]` é uma linha fixa ou referência, usada de t para t+1. O índice t é a fase. Cada fonte é independente das demais, condicionadas aos parâmetros fixos.
- `nodes`: lista topológica de `{name,size,initial,parents,tables}`. `parents` é lista de pares `[nome,lag]` com lag 0 ou 1 (lag 1 só para endógenos); `tables[phase]` contém o valor do nó para cada atribuição aos pais em ordem lexicográfica. `initial` é o valor em t=-1.

`worlds` mapeia nomes de mundos a listas de L dicionários de intervenções. Exemplo: `{'f':[{}], 'do0':[{'A':0}]}`. Uma intervenção dependente de nós locais utiliza `{'parents':[['Y',1]],'table':[1,0]}` para inverter um bit da etapa anterior. Pais e valores são validados. Todas as fases e linhas são verificadas, inclusive as que não são alcançadas.

Um evento é uma conjunção de células `[time,world,node,value]`, em índices temporais começando por zero. O evento vazio é verdadeiro. Fontes com o mesmo nome e tempo são compartilhadas em todos os mundos. Um escore é `{'constant':c,'terms':[{'weight':a,'event':e},...]}` e vale c+Σa·1_e. `constant` é opcional. Um objetivo é `{'kind':'mean'|'conditional'|'cvar','score':s,...}`. No modo condicional, `evidence` é uma conjunção e `minimum_evidence` é um limite estritamente positivo. Para CVaR, `alpha` é massa de cauda superior, não confiança. `stage=True` repete o escore (referências ao instante zero) ao longo do prefixo: se discount=1, usa média aritmética, e se discount<1, usa soma descontada normalizada por 1−discount, sem renormalizar o prefixo. Restrições são `{'score':s,'target':v}` ou `{'independence':{'left':e1,'right':e2,'given':e3},'target':v}`; v é racional ou intervalo fechado [l,u]. `dynamic_independence_constraints` gera todas as identidades de células de conjuntos disjuntos de variáveis.

## 3. Teorema de compilação polinomial de prefixos

Para um caminho latente u, suas probabilidades de transição fixas multiplicam-se em c_u≥0 e as linhas parametrizadas produzem o monômio θ^{e(u)}. Portanto, qualquer escore de uma trajetória compartilhada possui distribuição

L_θ(z) = Σ_{u:score(u)=z} c_u θ^{e(u)}.

A prova é a regra do produto seguida da avaliação determinística das equações. A soma sobre z é 1 em todo o produto de simplexes, por normalização sucessiva das linhas. A implementação percorre todos os caminhos com coeficiente formal positivo, agrega monômios e estatísticas suficientes para os escores, as evidências e as restrições. Nenhum ponto da malha numérica é necessário para compilar esse polinômio. O grau por bloco é limitado pelo máximo de suas ocorrências ao longo de um caminho. Ele pode ser maior que um, mesmo quando os sorteios em cada fonte são iid. No controle `reused-parameter`, P(X_0=1,X_1=0)=p(1−p); o máximo 1/4 não é encontrado nos dois vértices do simplex. O certificado por Bernstein fecha o intervalo [1/4,1/2] em [1/4,1/4] após uma bissecção.

## 4. Teorema de representação por leis de Bernstein

Seja C=∏_b conv(V_b) uma célula, com θ_b=Σ_i λ_{bi}v_{bi}, λ_b em um simplex. Denote por D_b o grau máximo do bloco no polinômio da lei. Cada monômio de grau d_b≤D_b é homogeneizado multiplicando-o por (Σ_i λ_{bi})^{D_b−d_b}=1. Expandir as formas lineares de coeficientes não negativos produz coeficientes c_e(z)≥0 para os monômios homogêneos λ^e. Divida cada coeficiente pelo produto dos multinomiais ∏_b {D_b choose e_b}. O resultado são leis L_e(z), com

L_θ = Σ_e [∏_b {D_b choose e_b} λ_b^{e_b}] L_e.

A soma sobre z dos coeficientes normalizados é 1: a soma das probabilidades de caminhos é identicamente 1 nos simplexes; após homogeneização, coincide com ∏_b (Σ_i λ_{bi})^{D_b} em todo o ortante positivo, por escala em cada bloco, e portanto coeficiente a coeficiente. Os coeficientes são leis auxiliares, não necessariamente leis atingíveis por um parâmetro comum. O verificador reconstrói todos os coeficientes e checa a normalização exata. Isso é importante: usar cada ocorrência de um parâmetro como variável independente sem impor sua igualdade alteraria o problema; aqui as coordenadas barycêntricas são compartilhadas.

Consequências: a esperança de um escore em C encontra-se entre os extremos das esperanças nas leis auxiliares. Para esperança condicional N/D, D>0, a razão é uma combinação convexa das razões auxiliares com pesos proporcionais a B_e D_e; coeficientes com D_e=0 não contribuem. Uma célula pode ser eliminada se max D_e < piso de evidência. Para o CVaR superior de massa α, a função da lei é côncava, pois é ínfimo de funcionais afins na lei. Logo min_e CVaR(L_e) é cota inferior. Para o suporte finito de perdas S, min_{η∈S} max_e [η+E_{L_e}(Z−η)_+/α] é cota superior. Não se afirma que o máximo de CVaR ocorra em um coeficiente. A mesma lógica funciona para escores assinados. Para restrições de independência A ⟂ B | C, o resíduo é P(ABC)P(C)−P(AC)P(BC), com todos os momentos em [0,1]. Limites para cada produto dão envelopes racionais para o resíduo; o condicionamento sobre eventos de massa zero satisfaz a identidade não normalizada vacuamente. A auditoria informa o tamanho do resíduo, não uma probabilidade condicional normalizada.

## 5. Envelope alternativo em variação total

Quando a quantidade de coeficientes excede a cota, usa-se um ponto central θ̄ da célula. Se d_b=max_{v∈V_b} TV(v,θ̄_b), então TV(θ_b,θ̄_b)≤d_b. Pré-sorteie pares maximalmente acoplados de realizações para cada linha parametrizada, com até D_b utilizações por caminho, independentemente entre blocos e usos. O evento de igualdade de todos esses sorteios tem probabilidade pelo menos ∏_b(1−d_b)^{D_b}. Use as mesmas realizações para as linhas fixas até um desacordo. Enquanto não houver desacordo, o caminho latente, os índices das linhas selecionadas e todas as trajetórias estruturais coincidem. Assim TV das leis de trajetórias ≤ ε=1−∏_b(1−d_b)^{D_b}. O argumento não supõe que os índices de linhas visitadas sejam independentes do passado. Para escore em [a,b], a diferença de médias é limitada por (b−a)ε; o CVaR pela mesma expressão dividida por α, usando a fórmula de excesso. Para média condicional, se a lei avaliada tem P(E)≥δ e o centro tem P(E)>0, a diferença é no máximo 2(b−a)ε/δ, obtida após transladar o escore por a e decompor a diferença de razões. Se o centro tem massa zero, usa-se a faixa global. Todas as cotas são intersectadas com a faixa do escore. A cobertura usa bissecção da maior aresta de um dos simplexes; cada célula é união de suas duas filhas. Ambos os envelopes se estreitam quando o diâmetro vai a zero, usando o fato de que os coeficientes de Bernstein são combinações de produtos de coordenadas dos vértices, normalizados, e coincidem com a lei no limite de uma célula degenerada. A regra de maior aresta, quando refinada indefinidamente em todos os ramos sem poda, tem diâmetros tendendo a zero. Os limites finitos de recursos podem impedir o fechamento; igualdades exatas podem exigir testemunhas irracionais.

## 6. Auditoria, perfis e jogos

Para restrições m_j(θ)∈[l_j,u_j], a auditoria minimiza max_j dist(m_j(θ),[l_j,u_j]). As faixas das células dão um limite inferior de distância, e um ponto racional qualquer dá um limite superior. `compatible` exige testemunha de discrepância zero, `incompatible` exige limite inferior estritamente positivo. Na otimização com restrições duras, uma célula é descartada somente quando sua faixa certificada não intersecta um alvo. `infeasible` exige eliminação de toda a cobertura, `undetermined` indica ausência de testemunha racional sem exclusão de todo domínio. Pontos factíveis limitam os extremos internamente, e a cobertura restante externamente. Igualdade de limites certifica o extremo. O perfil cardinal A_k=max_{|J|≤k} S(J) usa auditorias de todas as subfamílias e excesso coletivo A_n−A_2. No controle de duas fontes persistentes independentes, as exigências P(X_0=1)=1/2, P(Y_1=1)=1/2 e P(X_0=Y_1=1)=0 são incompatíveis coletivamente. O ótimo analítico é 1−sqrt(3)/2 e o intervalo [1/8,9/64] é certificado sem essa fórmula; subfamílias próprias têm valor zero.

O jogo `dynamic_causal_game` escolhe uma mistura privada w de escores/decisões do menu, e a natureza escolhe um único parâmetro factível θ antes de conhecer a realização da decisão. Para cada prior racional λ em testemunhas factíveis θ_j, min_d Σ_j λ_j E_{θ_j}[c_d] é cota inferior, pela desigualdade do máximo com a média. A cota superior é max_C U_C(Σ_d w_d c_d) sobre a cobertura. Os LPs numéricos propõem prior e política; a reprodução racional reconstrói ambos os limites. Uma mistura de parâmetros usada como prior não é automaticamente uma fonte fatorada admissível. O caso de duas decisões p e 1−p fecha em 1/2. Não é uma otimização geral sobre todas as intervenções de histórico arbitrário.

## 7. Relaxação da independência entre trajetórias

Fixe θ. Para cada fonte j enumere a distribuição de suas palavras L_j(u^j) no horizonte. Retire somente a independência entre fontes e permita uma distribuição conjunta q das palavras com marginais completas L_j. O LP tem variáveis q_u≥0, soma 1 e Σ_{u:u^j=v}q_u=L_j(v). Para escore c(u), os extremos são LPs certificados. A distribuição produto é factível, e suas esperança e posição no intervalo são verificadas. O relaxamento preserva toda a lei temporal de cada fonte (não apenas a marginal de cada instante), mas pode introduzir dependência cruzada antecipatória entre fontes. No exemplo de dois bits persistentes justos independentes, P(X_0=Y_1=1)=1/4; retirar a independência amplia os extremos para [0,1/2]. A relaxação não é um acoplamento causal bicausal, nem substitui a lei fatorada.

## 8. Intervenção, abdução e separação temporal

Para consultas contrafactuais condicionadas, o escore pode referenciar um mundo interveniente e as evidências outro. O cálculo soma sobre **os mesmos** caminhos latentes, reponderados pela evidência factual, e não sobre novos sorteios. No controle U persistente justo, A_t=U_t e Y_t=A_t xor U_t. Sem intervenção Y_t=0. Sob do(A=0), Y_t=U_t. Assim P(Y_1^{do(A=0)}=1)=1/2 e P(Y_1^{do(A=0)}=1 | A_0^f=1)=1. O efeito médio entre do(A=1) e do(A=0) é zero, mas a diferença dos ganhos individuais é ±1 equiprovável. Esse controle separa identificação de efeito médio de identificação contrafactual condicionada.

O DAG desenrolado contém um nó por fonte e tempo (compartilhado pelos mundos), e uma cópia por variável endógena, mundo e tempo. A intervenção constante elimina todas as setas de entrada; a intervenção de política substitui essas setas pelas dos pais declarados. Uma fonte tem seta de sua própria fatia anterior quando as linhas da fase não são todas identicamente iguais. O algoritmo de ancestralidade, moralização e conectividade após retirar o conjunto condicionado é o critério clássico de d-separação. Independências implicadas pelo grafo valem para cada θ fixo; misturar θ aleatoriamente não preserva necessariamente as mesmas independências. A ausência de separação não prova dependência para todo θ. O controle X_0,Y_1 de duas fontes persistentes independentes é separado; condicionar Z_1=X_1 xor Y_1 abre o colisor. O resíduo de uma célula de independência condicionada é 1/16.

## 9. Horizonte infinito descontado

Para escore de etapa c_t∈[a,b], defina J_H=(1−β)Σ_{t<H}β^t c_t. Para cada trajetória, J_H+β^H a≤J_∞≤J_H+β^H b. A desigualdade vale para expectativa e CVaR por monotonicidade e invariância por translação. Para extremos sobre todo parâmetro que satisfaça as restrições prefixais declaradas, soma-se a cota residual aos limites internos e externos apropriados: min∞∈[D_min+β^H a,U_min+β^H b], max∞∈[D_max+β^H a,U_max+β^H b]. O erro adicional do intervalo é β^H(b−a), sem fator 1/α. As restrições duras referem-se ao prefixo indicado; aumentar H mantendo a mesma evidência/restrições é permitido, mas impor novas restrições muda o estimando. O método não exige taxa de mistura. Para θ fixo, a média descontada é calculável exatamente pelo resolvente do kernel conjunto periódico, conforme seção seguinte.

## 10. Cadeia induzida e ganho assintótico exato

Com θ fixo, a fase, os estados de todas as fontes e as variáveis endógenas de todos os mundos formam um estado aumentado S_t=(t mod L,U_t,X_t^{(1)},...,X_t^{(w)}). Seu kernel é calculado pelo produto das linhas latentes e pela aplicação determinística das equações na próxima fase. A fase é incluída para transformar a dinâmica periódica em cadeia homogênea. O programa enumera apenas estados alcançáveis, preservando a distribuição inicial. Para escores de etapa, o teorema ergódico das cadeias finitas fornece ganho g_i(C) em cada classe recorrente C. As probabilidades de alcance das classes são calculadas por sistemas lineares racionais. A distribuição do ganho, diferença de ganhos ou amplitude dos ganhos é uma mistura finita com essas probabilidades. `dynamic_causal_fixed` calcula a média e o CVaR dessa distribuição, inclusive com múltiplas classes ou periodicidade. Para `criterion='stage'` e β<1, fornece também média descontada exata (1−β)μ(I−βP)^−1c. Não calcula CVaR descontado exato pelo resolvente. O controle Bernoulli justo persistente tem ganho aleatório {0,1} equiprovável e CVaR_{1/2}=1, enquanto a fonte iid justa tem ganho determinístico 1/2 e CVaR=1/2, apesar de as marginais de cada etapa coincidirem. Para o processo alternante, o ganho também é 1/2.

## 11. Integração com otimização assintótica contínua

Se há exatamente um bloco θ de dimensão até seis e no máximo uma fonte consulta esse bloco em cada fase (e na inicialização), cada linha do kernel aumentado é afim em θ. O programa constrói a união dos estados alcançáveis usando o centro do simplex, cujo suporte contém o de todo parâmetro. Introduz um estado transiente inicial artificial para representar a distribuição inicial parametrizada; sua perda não afeta médias de horizonte infinito. A cadeia resulta da combinação convexa dos kernels calculados nos vértices. O verificador reconstrói todos os kernels e os vincula ao certificado `parametric_global_average` de 1.6.40. Esse certificado estratifica suportes e usa razões de polinômios de florestas de Markov, não uma continuidade falsa na fronteira. Escores de etapa para essa redução devem estar em [0,1]. São admitidos custo médio de etapa, objetivo sobre ganhos recorrentes e CVaR do objetivo sobre ganhos. Não se aplica a vários blocos independentes desconhecidos ou a produtos não afins de parâmetros dentro de uma fase, nem incorpora restrições de momentos prefixais na otimização assintótica. Nesses casos, a extensão oferece avaliação de mecanismos fixos e otimização descontada, mas não declara um ótimo global sem desconto.

Controle: fonte iid Bernoulli(p), X_t=X_{t-1} xor U_t, X_{-1}=0. Para p=0, o ganho é 0; para 0<p<1, a simetria e a irreducibilidade dão ganho 1/2; para p=1, a alternância determinística também dá 1/2. O máximo e o mínimo são certificados exatamente, incluindo a fronteira descontínua. O CVaR do ganho recorrente nesse controle tem os mesmos extremos. Este exemplo é um controle matemático, não um resultado empírico.

## 12. Reproduzir

```python
from mobs.dynamic_causal import dynamic_causal_bounds, dynamic_causal_fixed
from mobs.dynamic_causal_benchmark import binary, S, ev, mean, prob
from mobs.verify import verify_job
G, W = binary(unknown=True)
q = mean(S((1, ev(0,'X',1)+ev(1,'X',0))))
assert verify_job(dynamic_causal_bounds(G,W,2,q,depth=1))['maximum'] == [0.25,0.25]
G,W = binary('persistent')
assert verify_job(dynamic_causal_fixed(G,W,[prob(0,'X')]))['cvar'] == 1
```

```bash
python -m mobs run examples/dynamic_causal.json --out resultado.json
python -S -m mobs.verify resultado.json
python -S -m mobs.verify reference.json
python -m unittest discover -s tests -p test_dynamic_causal.py -v
sha256sum -c SHA256SUMS
```

Limites computacionais: oito fontes, até 64 estados de fonte (parâmetro desconhecido de dimensão até oito), 16 nós endógenos de até oito valores, oito mundos, 12 blocos de parâmetros, produto de dimensões até 4096, período até oito, prefixo até 16, 100 mil folhas e 150 mil passos de enumeração, até 512 leis de Bernstein e 160 mil produtos banco-coeficiente por célula antes do envelope TV, profundidade do proponente até dez, 2047 chaves de subdivisão no verificador, 256 perdas distintas e 32 restrições; limites adicionais de operações. A cadeia fixa admite até 64 estados alcançáveis, a redução afim até 12 incluindo o estado inicial artificial, e a relaxação de trajetórias até 4096 palavras conjuntas e dois milhões de células LP. `dynamic_response_node` admite até 64 tipos de resposta (se lei desconhecida, dimensão do parâmetro até oito). As restrições computacionais podem rejeitar instâncias, e nem toda instância dentro dos limites elementares cabe nos limites combinados. A verificação racional é reprodução do contrato, não formalização em Lean nem revisão independente por pares. Não há identificação automática de estrutura causal, garantias de cardinalidade latente suficiente, SCM cíclico contemporâneo, processos contínuos, fatorações temporalmente irrestritas de horizonte infinito, ou otimização média global para todo kernel polinomial não afim. A classe de intervenção é fornecida pelo usuário; o código não infere observabilidade clínica ou física. As fontes primitivas são independentes para parâmetros fixos, e o grafo dinâmico causal não implica que os parâmetros sejam conhecidos empiricamente.

## Referências de fundamentação

- Bongers, S.; Forré, P.; Peters, J.; Mooij, J. M. Foundations of Structural Causal Models with Cycles and Latent Variables. *Annals of Statistics*, 2021.
- Boeken, P.; Mooij, J. M. Dynamic Structural Causal Models. 2024. https://arxiv.org/abs/2406.01161
- Buesing, L. et al. Woulda, Coulda, Shoulda: Counterfactually-Guided Policy Search. ICLR, 2019.
- Integrating Markov processes with structural causal modeling enables counterfactual inference in complex systems. NeurIPS, 2019. https://proceedings.neurips.cc/paper/2019/hash/2d44e06a7038f2dd98f0f54c4be35e22-Abstract.html
- Rockafellar, R. T.; Uryasev, S. Optimization of Conditional Value-at-Risk. *Journal of Risk*, 2000.
- Farouki, R. T. The Bernstein polynomial basis: A centennial retrospective. *Computer Aided Geometric Design*, 2012.
- Referências e demonstrações complementares: `FATORACOES_CAUSAIS_INDEPENDENCIAS_LATENTES.md`, `ACOPLAMENTOS_ESTRUTURAIS_DEPENDENCIA_TEMPORAL.md`, `OTIMIZACAO_GLOBAL_CONTINUA_SEM_DESCONTO.md`, `CVAR_MINIMAX_TRAJETORIAS_CONJUNTAS.md`.
