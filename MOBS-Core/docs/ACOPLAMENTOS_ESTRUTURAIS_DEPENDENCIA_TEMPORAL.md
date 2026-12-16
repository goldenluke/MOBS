# Acoplamentos estruturais com dependência temporal irrestrita

MOBS Core 1.6.41 — especificação matemática, contratos e algoritmos. Extensão abstrata do Core 1.6.40. As construções clássicas de extensão de processos, programação linear, teoria ergódica, cadeias finitas e programação dinâmica são integradas à teoria de obstruções minimax; não se reivindica prioridade científica.

## 1. Espaço de leis e informação

Sejam Ω={0,...,K−1} os tipos de resposta estrutural, na ordem lexicográfica produzida por `structural_multiworld_contract.spec`. O politopo de leis de uma etapa é P={p≥0:Ap=b}, que inclui normalização, marginais por contexto e eventos estruturais de uma etapa. Supõe-se P não vazio. Cada tipo f é uma tabela de respostas para todos os contextos, de modo que dois mundos que consultam o mesmo contexto no mesmo instante recebem a mesma resposta. A dinâmica conjunta determinística condicionada ao tipo é s'=J(s,f). O estado inicial s₀ tem lei μ e é independente da sequência inteira de tipos. O estado inicial pode ter dependência entre mundos; a independência exigida é entre esse estado e a fonte temporal. O estado s_t não é dado à fonte como observação adicional. A fonte pode conhecer o histórico dos tipos e a distribuição inicial, mas não sua realização privada.

Uma lei Λ em Ω^N é admitida por um dos contratos seguintes:

- `marginal`: A Law(U_t)=b para cada t. Não se exige estacionariedade, ergodicidade, independência, memória finita ou preservação do kernel condicional ao histórico físico. Em particular, a marginal do tipo em cada instante pode ser correta e a distribuição da resposta condicionada ao estado corrente pode diferir do kernel nominal. É uma classe de mecanismos latentes temporalmente dependentes, não a classe de acoplamentos bicausais de processos Markov de marginais fixas.
- `stationary`: o contrato marginal e invariância estrita da lei da sequência por deslocamento. Opcionalmente, são impostas probabilidades de eventos em blocos de comprimento finito. O processo físico iniciado em μ não precisa ser estacionário.
- `conditional`: A Law(U_t | U_0,...,U_{t−1})=b quase certamente. Mantém-se coerência a cada história de tipos. Como o estado inicial é independente de toda a sequência, essa restrição implica a lei nominal de cada contexto também condicionada ao passado físico e à realização inicial. Se P é singleton, os tipos são iid. Se P possui vários pontos, o acoplamento estrutural pode mudar adaptativamente sem quebrar as marginais condicionais. Esta classe contém os mecanismos condicionais baseados em toda a história, não apenas MDPs estacionários.

Os dois últimos contratos estão contidos no primeiro, mas geralmente são incomparáveis. Um sorteio persistente de um bit justo é estacionário, porém não satisfaz o contrato condicional singleton; uma escolha de leis condicionais variando deterministicamente com o relógio pode ser não estacionária. A restrição de causalidade aqui é sobre o histórico declarado, não sobre uma filtração que contenha sementes não reveladas. As fontes são exógenas à realização de μ; isso exclui políticas que escolhem a lei após ver um estado inicial aleatório.

## 2. Teorema da cobertura completa por palavras

Para H≥1, use variáveis p_w para todas as palavras w∈Ω^H. O politopo contém p≥0 e Σp=1. No contrato marginal as demais igualdades são

Σ_w A_{r,w_t}p_w=b_r, t=0,...,H−1.

No contrato condicional, para cada prefixo h∈Ω^t e cada linha r,

Σ_{w:w_{<t}=h}(A_{r,w_t}−b_r)p_w=0.

A segunda fórmula evita dividir por probabilidades de histórias nulas. Para histórias positivas, a divisão recupera exatamente a lei condicional. Não se deve substituir estas igualdades por igualdades somente condicionadas ao último tipo.

**Teorema 1.** Cada um dos politopos é exatamente a projeção sobre os primeiros H tipos da respectiva classe infinita. Necessidade segue por marginalização. Suficiência: para o contrato marginal, prolongue a palavra sorteada por uma sequência independente iid com qualquer p∈P. O mesmo prolongamento é válido para o contrato condicional, uma vez que as histórias positivas do prefixo já satisfazem as restrições. O prolongamento não depende da realização do estado inicial. O valor de qualquer funcional de um prefixo é, portanto, otimizado sobre todas as leis temporais da classe, não apenas sobre um catálogo de processos de memória limitada.

## 3. Teorema de extensão estacionária

Adicione a restrição de deslocamento para cada h∈Ω^{H−1}:

Σ_f p_{hf}=Σ_f p_{fh}=:m_h.

Imponha as igualdades marginais para o primeiro tipo. Pela igualdade de deslocamento elas valem em todas as posições. Um evento de bloco com comprimento ℓ≤H é definido por uma coleção de palavras E⊂Ω^ℓ e alvo q; imponha Σ_{w:w_{<ℓ}∈E}p_w=q. O mesmo evento terá essa probabilidade em qualquer posição de um processo estacionário.

**Teorema 2.** As igualdades de deslocamento são necessárias e suficientes para a existência de uma extensão estacionária de p_w que preserva os eventos especificados. Para H>1 construa uma cadeia sobre as histórias h de comprimento H−1 com m_h>0. Em h, emita f com probabilidade p_{hf}/m_h e mude para o sufixo de hf de comprimento H−1. O fluxo que entra em h é Σ_f p_{fh}=m_h, logo m é estacionária. Começando com m, a lei de qualquer bloco de H emissões é p_w: o histórico após H−1 emissões é a sequência dessas emissões; sua distribuição é m; a próxima emissão tem a probabilidade definida. Para H=1 basta a fonte iid. Isso constrói uma extensão estacionária de ordem até H−1 sem presumir que todas as fontes admissíveis possuam essa ordem. Para H fixo, não se perde nenhuma lei de bloco; para H crescente a ordem da testemunha pode crescer. Uma restrição de evento de comprimento superior a H é rejeitada; não se presume a possibilidade de extensão sob restrições que não tenham sido impostas.

A função `stationary_block_source` reconstrói uma fonte a partir da solução primal de um prefixo estacionário. Ela reproduz a lei completa do bloco, não apenas suas marginais. O módulo de fontes pode revalidar eventos fornecidos. Em horizonte infinito, essa extensão é uma testemunha admissível, não necessariamente uma fonte ótima para um objetivo diferente do prefixal.

## 4. Otimização e certificado racional

Se r(s) é o vetor de perdas dos mundos, `payoff` herda spread, max_regret, difference (assinada), tail (estrita) e excess. Seja c(s)=payoff(r(s)). Para cada palavra, evolua s_t=J(s_{t−1},w_{t−1}) e avalie a lei do funcional sob μ, independente da palavra. São implementados: `average_stage` (T^{-1}Σc(s_t)), `gain_risk` (payoff do vetor de médias finitas), `terminal` (c(s_H)), `crossing` (indicador de cruzamento estrito da fronteira afim pela soma de c(s_t), t≥1) e `discounted_stage` (soma descontada normalizada, com perdas antes da transição). Em particular, média do spread e spread das médias são objetivos diferentes. A palavra tem H tipos mesmo quando a última transição não é necessária para o custo; sua inclusão não restringe o prefixo por causa dos teoremas de extensão.

O custo esperado é linear na distribuição das palavras, com coeficiente c_w=E_μ[Z_H|w]. Para min c^T p sujeito a A'p=b', B'p≤d', 0≤p≤1, o certificado armazena primal factível p, multiplicadores y livres e z≤0. O limite inferior é b'^T y+d'^T z+Σ_j min(0,c_j−(A'^T y)_j−(B'^T z)_j), que decorre de minimizar o resíduo no cubo. O limite superior é c^T p. A maximização usa −c. A igualdade é checada racionalmente. O LP numérico é somente proponente; falha de viabilidade numérica não constitui certificado de impossibilidade. `temporal_structural_audit` fornece diagnóstico da compatibilidade de eventos em vez de presumir que todo catálogo é coerente. As restrições estruturais duras de uma etapa devem ser factíveis (a auditoria anterior pode testá-las).

## 5. CVaR temporal e extensão descontada

Para cada palavra, a distribuição de Z_H sob μ contém átomos (z,p_{z|w}); portanto a distribuição conjunta de Z_H tem massas p_w p_{z|w}. A independência de μ é importante: o solucionador não pode selecionar a palavra depois de conhecer o estado inicial. Para massa de cauda α∈(0,1], o mínimo de CVaR troca as duas minimizações em p e η da representação η+E(Z_H−η)_+/α. Basta enumerar todos os valores de suporte de Z_H, inclusive quando as perdas são assinadas. O máximo usa a formulação linear com variáveis q_{w,z}≥0, Σq=1, α q_{w,z}≤p_w p_{z|w}; maximize Σq_{w,z}z. A dualidade do CVaR para cada p demonstra equivalência. Não é CVaR da perda média condicional à palavra, nem média de CVaRs condicionais.

**Teorema 3.** Para 0<β<1, J_∞=(1−β)Σ_{t≥0}β^t c(s_t). Se c(s)∈[a,b], vale J_H+β^H a≤J_∞≤J_H+β^H b trajetória a trajetória. Por extensão de toda lei prefixal, o ínfimo infinito fica entre o limite inferior do ínfimo prefixal mais β^H a e o valor primal minimizante mais β^H b. O supremo recebe os deslocamentos correspondentes. O mesmo se aplica ao CVaR graças à monotonicidade e invariância por translação. Se os LPs fecham exatamente, a largura do intervalo é β^H(b−a); com gap do LP, soma-se esse gap. Isso é uma convergência matemática no H ilimitado; a implementação limita a enumeração de palavras. O valor é normalizado, não a soma descontada não normalizada. A prova é uniforme sobre todos os históricos e não requer mistura rápida.

Para cruzamento infinito de uma fronteira b₀+ct, os extremos prefixais fornecem cotas inferiores dos extremos correspondentes. Se c≥max_s c(s), nenhum cruzamento novo pode ocorrer após H quando não houve cruzamento no prefixo, pois a diferença acumulada em relação à fronteira é não crescente. Nesse caso o resultado é exato. Nos demais casos retorna-se a cota superior 1, sem presumir concentração martingal para fontes arbitrariamente dependentes. Pela extensão e compacidade, em teoria o supremo e o ínfimo de probabilidade de cruzamento eventual podem ser aproximados de baixo pelos respectivos extremos prefixais: para o ínfimo, os subníveis compactos e encaixados dos funcionais prefixais contínuos provam a troca do ínfimo com o limite crescente. Isso não produz uma cota superior efetiva de erro em geral.

## 6. A média infinita pode não existir

No controle `lag`, um mundo retém o último bit e o outro o penúltimo (histórias iniciais zero). Para t≥2 o spread é |U_{t−1}−U_{t−2}|. Com um bit inicial justo B, tome U_t=B XOR d_t, onde d_t é uma sequência determinística. Todas as marginais são justas. Escolha blocos alternados de incrementos d_t XOR d_{t−1} iguais a 0 ou 1, de comprimentos que dominam a soma de todos os blocos anteriores (por exemplo 2^{2^k}). As médias do spread ao final dos blocos aproximam-se alternadamente de 0 e 1. Portanto nem a média por trajetória nem a média esperada possuem limite em geral. A prova não é uma simulação e usa uma única fonte válida na classe marginal.

O módulo `temporal_structural_average` considera o custo médio **esperado** de etapa: extremos inferior e superior das acumulações assintóticas (liminf e limsup de E[T^{-1}Σc(s_t)]). Os limites externos valem para todos os pontos de acumulação, e os internos são valores atingidos por fontes em que o limite existe. Assim o mesmo intervalo certifica os extremos dos limites existentes, e também os respectivos extremos de liminf/limsup. Não se reivindicam limites para E[limsup da média por trajetória] sob fontes gerais, nem otimalidade global de CVaR dos ganhos limites sem hipóteses de existência.

## 7. Relaxação por ocupação no autômato de mapas

Para evitar que o cálculo dê à fonte acesso indevido ao estado inicial, seja S₀ o suporte de μ e construa o mapa Y_t=(J_{w_{<t}}(s))_{s∈S₀}. Ele é determinado pelo histórico de tipos. A recompensa c̄(Y)=Σ_{s∈S₀}μ_s c(Y(s)) é a esperança de c(s_t) condicional à sequência. Enumere os mapas alcançáveis por aplicação de cada tipo; isso é finito, embora possa ser exponencial.

**Teorema 4.** Seja z_T(y,f)=T^{-1}Σ_{t<T}Pr(Y_t=y,U_t=f). Então z_T≥0, Σz_T=1, e o resíduo de balanço em y é [Pr(Y₀=y)−Pr(Y_T=y)]/T. Assim qualquer ponto de acumulação z satisfaz

Σ_f z(y,f)=Σ_{y',f:J(y',f)=y}z(y',f).

Para o contrato marginal e estacionário, A Σ_y z(y,·)=b. Para o condicional vale adicionalmente A z(y,·)=b Σ_f z(y,f). Como a recompensa média é linear em z_T, os extremos do LP de ocupação são limites externos rigorosos para todos os pontos de acumulação. O balanço não prova que uma ocupação arbitrária seja alcançável com as restrições em cada instante a partir de Y₀; a relaxação pode ser estrita. A estacionariedade da fonte é mais forte que as restrições de ocupação. O relatório `outer_occupation` contém os limites externos combinados com o teste de cociclo, quando aplicável. A otimização geral de médias com eventos de defasagem adicionais ainda não está na interface; esses eventos são admitidos para prefixos estacionários, desconto e fontes explicitamente fornecidas.

## 8. Testemunhas internas sem desconto

Para marginal e estacionário, enumere palavras periódicas de comprimentos até L, removendo rotações duplicadas. Para cada palavra w, selecione uma fase inicial uniforme, independentemente de μ, e repita w. A fonte é estritamente estacionária; seu custo médio é calculado pela média dos ciclos do par (estado, fase). O politopo de misturas iniciais dessas fontes impõe A vezes a frequência média de tipos igual a b; componentes individuais não precisam satisfazer as marginais, pois a distribuição da mistura é o mecanismo admissível. O custo médio é linear na mistura. A LP de testemunhas produz limites internos e os pesos/periodicidades são entregues em `periodic`. Para conditional, não se usa a mistura de palavras, pois ela geralmente viola o contrato condicional.

Fontes explícitas têm estados internos i, distribuição inicial q, distribuição de emissão E_i(f), transição D_{i,f}(j). A matriz interna é P_ij=Σ_f E_i(f)D_{i,f}(j). O verificador checa A E^T (qP^t)^T=b para t=0,...,n−1; Cayley–Hamilton garante as igualdades para todos os tempos (para cada linha, use o vetor E a−b_r 1). Em stationarity exige qP=q (condição suficiente para estacionariedade das emissões); em conditional exige todas as linhas E_i∈P, condição suficiente mais forte que o contrato condicional ao histórico observado. Eventos temporais de uma fonte estacionária são verificados por produtos de matrizes de emissão e atualização. O estado conjunto (i,s) é uma cadeia finita e permite avaliar médias, risco dos ganhos limites e CVaR desses ganhos exatamente, inclusive com classes recorrentes múltiplas. Não se confunde a avaliação exata de fontes finitas com uma enumeração completa de fontes infinitas.

## 9. Teorema de optimalidade condicional sem limite de memória

No contrato condicional, dada a história de tipos pode-se escolher qualquer lei em P. No autômato de mapas essa escolha gera uma linha de transição linear em p. O conjunto P é um politopo compacto; escolha seus vértices como ações de um MDP finito. Toda escolha de p equivale a uma mistura dos vértices, inclusive quando depende de todo o passado. Para custo médio esperado de um MDP finito, existe um seletor estacionário determinístico ótimo para maximização e para minimização, incluindo o caso multiclasse. Uma prova usa o número finito de seletores descontados ótimos: uma subsequência de fatores descontados tendendo a 1 fornece um seletor com desigualdades ganho/viés. A expansão do valor é g/(1−β)+h+O(1−β); na maximização, P_a g≤g e, nas ações com igualdade, c+P_a h≤g+h. Somar K g a h para K suficientemente grande estende a segunda desigualdade a todas as ações. A telescopagem limita EΣc≤T g(Y₀)+osc(h+Kg) para qualquer política histórica. O seletor atinge o ganho; inverter sinais prova a minimização. Logo enumerar todos os mapas de vértices para os estados Y fornece extremos exatos mesmo diante de fontes de memória arbitrária. É uma redução específica do contrato condicional e do objetivo aditivo esperado, não uma solução geral do contrato marginal ou do CVaR infinito.

`enumerate_conditional=True` verifica cobertura completa de até 4096 mapas, com limites adicionais de vértices herdados. O relatório inclui as linhas testemunhas por estado do autômato. Quando não se pede enumeração, o LP de ocupação e as testemunhas de fontes ainda produzem limites válidos.

## 10. Teorema de cociclo binário estacionário

Suponha que c(s) assume somente a,b com a<b, e que cada tipo f ou preserva ou inverte o bit ε(s)=(c(s)−a)/(b−a) de maneira independente do estado: ε(J(s,f))=ε(s) XOR k(f). O código verifica a identidade para todos os estados e tipos. Para fonte estacionária, introduza uma fase de sinal independente e justa Z₀∈{−1,1} e Z_{t+1}=Z_t(−1)^{k(U_t)}. A transformação que desloca a fonte e multiplica o sinal preserva a medida produto, pois um sinal justo permanece justo condicionalmente à fonte. A sequência Z_t é estacionária e E[Z₀Z_t]=E[∏_{j<t}(−1)^{k(U_j)}]. Pelo teorema ergódico médio aplicado ao operador isométrico da transformação, o limite de Cesàro dessas correlações é ||Proj_{inv} Z₀||²≥0, e não supera 1. Assim a média esperada da paridade ímpar tem limite em [0,1/2]. Se c₀=Eμ c(s₀), a independência inicial implica que o ganho médio esperado está entre c₀ e (a+b)/2 (em qualquer ordem). Intersecte esse intervalo com o envelope de ocupação. Isso não pressupõe ergodicidade nem memória finita da fonte. No controle de paridade, o máximo é 1/2 para fonte estacionária; para marginal, uma fonte que produz uma primeira discordância certa e depois sempre concordância preserva as marginais de cada contexto e mantém o spread 1 indefinidamente. No contrato condicional, a mesma estratégia é admissível (escolha condicional de uma lei anticorrelacionada e depois uma correlacionada), e a enumeração confirma máximo 1. O teorema não é transferido para recompensas de mais de dois níveis ou para flips que dependam do estado.

## 11. Auditoria de obstruções temporais coletivas

Três contextos binários justos A,B,C. Impor P(A_t≠B_{t+1})=1, P(B_t≠C_{t+1})=1, P(A_t≠C_{t+2})=1. Pela estacionariedade, as duas primeiras restrições implicam A_t=C_{t+2} quase certamente, em contradição com a terceira. Toda dupla é realizável usando fontes persistentes com relações apropriadas entre os contextos. A soma das probabilidades de discordância nas três arestas é ≤2, logo o erro uniforme mínimo é ≥1/3. Uma mistura uniforme das atribuições persistentes que violam exatamente uma aresta, junto de suas complementares, atinge 1/3. O LP de auditoria permite desviar cada probabilidade alvo de até δ e minimiza δ sob as demais igualdades duras. A extensão estacionária prova que δ=0 equivale à coerência temporal global para os eventos finitos declarados. O perfil cardinal é (0,0,1/3). Não se aplica automaticamente uma lei cardinal que force a obstrução global a ser detectável nos pares.

## 12. Integração e reprodução

O adaptador `temporal_structural_endogenous` reutiliza a construção de contextos (regime, estado físico, ação) de 1.6.39 para controladores e adversários determinísticos de memória finita. As histórias em cada mundo evoluem de modo próprio sob a mesma sequência de tipos. A sequência temporal não necessita ser Markoviana. Não se resolve nesta versão a coordenação arbitrária das sementes de controladores estocásticos, regras adversariais estocásticas ou variáveis latentes sujeitas a independências causais gerais.

```python
from mobs.temporal_structural import temporal_structural_average, temporal_structural_prefix, stationary_block_source, temporal_structural_source
from mobs.temporal_structural_benchmark import lag, flip_event
from mobs.verify import verify_job
M, W, I = lag()
assert verify_job(temporal_structural_average(M,W,I,period=2))['maximum'] == [1,1]
j = temporal_structural_prefix(M,W,I,4,mode='stationary',events=[flip_event('1/4')])
s = stationary_block_source(j)
print(verify_job(temporal_structural_source(M,W,I,s,mode='stationary',events=[flip_event('1/4')]))['value'])
```

```bash
python -m mobs run examples/temporal_structural.json --out resultado.json
python -S -m mobs.verify resultado.json
python -m unittest discover -s tests -p test_temporal_structural.py -v
python -S -m mobs.verify reference.json
sha256sum -c SHA256SUMS
```

Limites: até 16 tipos de resposta (além das restrições herdadas), H≤16 e K^H≤4096, 1,6 milhão de células estimadas para LPs de palavras, até 64 limiares de CVaR e limites adicionais de átomos e células; até 16 eventos (6 no perfil), 64 estados do autômato de mapas, 64 estados da fonte explícita e 128 estados do produto, até 4096 palavras de menu periódico antes de eliminar rotações, comprimentos até 12; até 8 fontes explícitas incluindo baseline iid. A enumeração condicional de vértices utiliza o limite herdado de até 6 vértices e 4096 seletores, com limite de trabalho. Recursos insuficientes podem ocasionar rejeição explícita ou intervalos. Não se promete fechamento de todo intervalo de média não descontada, nem um procedimento geral para CVaR de limites assintóticos em fontes de memória arbitrária ou para dependências entre fontes e o estado inicial. A classe de leis temporais é irrestrita nos teoremas prefixais e descontados, não nos recursos do algoritmo. Não há formalização Lean nem validação externa.

## Referências

- Puterman, M. L. *Markov Decision Processes: Discrete Stochastic Dynamic Programming*. Wiley, 1994. (Critério médio, seletores estacionários e caso multiclasse.)
- Walters, P. *An Introduction to Ergodic Theory*. Springer, 1982. (Teorema ergódico médio.)
- Rockafellar, R. T.; Uryasev, S. Optimization of conditional value-at-risk. Journal of Risk, 2000.
- Notas herdadas `ACOPLAMENTOS_ESTRUTURAIS_MULTI_MUNDO.md`, `OTIMIZACAO_GLOBAL_CONTINUA_SEM_DESCONTO.md`, `COMPARADORES_ENDOGENOS_HORIZONTE_INFINITO.md`.
