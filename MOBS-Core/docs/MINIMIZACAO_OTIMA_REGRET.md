# Minimização ótima de regret: obstruções cardinais de decisão sequencial

MOBS Core 1.6.24. Desenvolvimento matemático e computacional abstrato. A presente extensão não alega prioridade para dualidade minimax, Bellman, bandits simétricos, desigualdades de concentração ou Bernstein. O objeto integrado é a certificação do regret e de seus perfis cardinais, com comparador informacional explícito.

## 1. Contrato e objeto de estudo

Seja um catálogo de modelos persistentes \(i=1,\ldots,n\), cada um com estados ocultos finitos, distribuição inicial \(\mu_i\), ações comuns \(A\) e observações comuns \(O\). Os números de estados podem diferir. O kernel conjunto é \(M_{i,a}(x;o,y)\), estocástico em \((o,y)\). A perda esperada instantânea \(c_i(x,a)\in[0,1]\) é avaliada antes da transição. A política vê somente ações e observações passadas; a perda não é automaticamente observada. Se observada, deve ser codificada no alfabeto O e no kernel. O modelo não muda durante a trajetória. Não há observação inicial além da distribuição especificada. As ações têm custos determinísticos comuns \(b_a\ge0\), com orçamento rígido de trajetória \(B\). O horizonte H é fixo, sem parada antecipada. O desconto é \(0<\beta\le1\).

\[
J_i^H(\pi)=\mathbb E_i^\pi\sum_{t=0}^{H-1}\beta^t c_i(X_t,A_t),\qquad C_i^H=\inf_{\pi\in\Pi}J_i^H(\pi).
\]

O comparador conhece i e as distribuições, não o estado oculto, e pertence à mesma classe adaptativa admissível. O estimador não conhece i. Definimos regret esperado (pseudo-regret no caso bandit) \(R_i(\pi)=J_i^H(\pi)-C_i^H\). É não negativo e limitado por \(M_H=\sum_{t<H}\beta^t\). Não é o regret realizado contra uma ação escolhida retrospectivamente após conhecer a trajetória, nem contra um controlador plenamente observável.

\[
V(J)=\inf_{\pi\in\Pi}\max_{i\in J}R_i(\pi),\quad A_k=\max_{1\le |J|\le k}V(J).
\]

Na comparação open-loop, restringimos o aprendiz a escolher uma sequência completa antes de observar; o comparador permanece adaptativo. Assim, a diferença mede a vantagem da adaptação relativamente ao mesmo referencial. Um perfil completo tem \(A_1=0\), pois um único cenário conhecido permite usar seu próprio oráculo. O perfil pode ser zero mesmo quando a perda minimax absoluta é positiva; por exemplo um único modelo cego com dois estados equiprováveis e perdas incompatíveis.

## 2. Teorema: dualidade e certificado de regret

O horizonte finito e os alfabetos finitos implicam um conjunto finito P de árvores de decisão determinísticas admissíveis. A política aleatorizada pode ser realizada sorteando uma árvore no início (fixar a fonte de aleatoriedade converte qualquer política em árvore; o sorteio não depende do modelo). Defina \(G_{i,p}=J_i(p)-C_i\). Pelo teorema minimax para matrizes finitas,

\[
V(J)=\min_{w\in\Delta(P)}\max_{i\in J}\sum_p w_pG_{i,p}=\max_{\lambda\in\Delta(J)}\min_{p\in P}\sum_i\lambda_iG_{i,p}.
\]

Para uma coleção finita proposta de árvores, pesos racionais w e prior racional \(\lambda\), o verificador calcula

\[
D=\min_{p\in P}\sum_i\lambda_iJ_i(p)-\sum_i\lambda_i C_i,\quad U=\max_i\sum_p w_pJ_i(p)-C_i.
\]

Então \(0\le D\le V\le U\). O mínimo dual é sobre TODAS as árvores admissíveis, não só as colunas propostas. Se D=U, as estratégias são ótimas globalmente. O mestre LP propõe pesos e priors; a reconstrução racional pode deixar gap mesmo se o mestre numérico aparentemente fechou. O verificador rejeita árvores que violam o orçamento inclusive em ramos de probabilidade zero. A política é executável sorteando uma árvore com pesos w e seguindo os filhos indexados pelas observações. A classe open-loop usa exatamente a mesma dualidade com colunas de sequências.

## 3. Teorema: Bellman com massas não normalizadas

No histórico h, seja \(v_i(x)=\lambda_i\Pr_i(h,X=x)\) com a probabilidade condicional à sequência de ações do histórico. O próximo vetor é \(v'_i=v_iM_{i,a,o}\). Para h etapas restantes e orçamento b, a recursão é

\[
F_h(v,b)=\min_{a:b_a+(h-1)\min b_{a'}\le b}\left[\sum_{i,x}v_i(x)c_i(x,a)+\beta\sum_o F_{h-1}(v_iM_{i,a,o},b-b_a)\right],\quad F_0=0.
\]

Prova: para uma primeira ação fixa, os ramos observacionais são disjuntos e seus custos esperados ponderados somam-se. Cada ramo permite uma escolha independente de árvore restante, de modo que a indução no horizonte prova a igualdade. A condição de orçamento garante a existência de uma continuação em todos os ramos. Não se normalizam as massas, de modo que ramos impossíveis são tratados sem dividir por zero. O comparador C_i é obtido com prior pontual no modelo i; os demais modelos têm massa zero. A classe open-loop soma os operadores observacionais antes da recursão e não permite escolhas por ramo.

Geração de colunas: iniciar pelas melhores respostas aos priors pontuais; resolver o mestre restrito; avaliar seu prior dual pela recursão exata e acrescentar a melhor resposta. Em aritmética ideal com mestre exato, gap positivo implica uma coluna nova e a finitude garante terminação. Na implementação, limitam-se rodadas e usam-se propostas numéricas, com melhor limite inferior e superior armazenados independentemente. Não se alega terminação exata geral sob arredondamento. O custo da busca Bellman é exponencial em H no pior caso, limitado por \(\sum_{t=0}^H(|A||O|)^t\) chamadas antes de memoização, multiplicado pelo custo dos produtos de matrizes. O LP tem uma variável por coluna; o verificador não importa o LP.

## 4. Teorema: perfil cardinal e lei aditiva

\(V(J)\) é monótono por inclusão; \(A_1=0\) e \(A_n=V([n])\). Para \(k\le\ell\),

\[
A_k\ge\max(0,\frac{\ell A_\ell-(\ell-k)M_H}{k}).
\]

Prova: escolha uma subfamília L de ordem no máximo \(\ell\) que maximize o perfil (pode estendê-la a tamanho exatamente \(\ell\) pela monotonicidade). Para cada subconjunto J de tamanho k de L, escolha uma política aproximadamente ótima. Misture-as uniformemente. Cada cenário pertence à fração k/ell dos subconjuntos, onde seu regret é no máximo \(A_k+\epsilon\); fora deles, no máximo M_H. Logo \(A_\ell\le k(A_k+\epsilon)/\ell+(1-k/\ell)M_H\); tome epsilon a zero. As restrições de trajetória são preservadas. A implementação enumera até oito cenários e aplica a lei a partir de uma cota global inferior. Esta lei não presume que as leis multiplicativas de recuperação terminal se transfiram a regret acumulado, porque os offsets de oráculo e as decisões sequenciais mudam o problema.

## 5. Teorema: extensão contínua multiafim

Para \(\theta\in[0,1]^d\), fornecemos \(2^d\) modelos com espaço de estados comum, ordenados por índices binários lexicográficos. Interpolamos distribuições iniciais, kernels e perdas por pesos \(w_b(\theta)=\prod_j\theta_j^{b_j}(1-\theta_j)^{1-b_j}\). Os pesos são não negativos e somam um. A mistura define um kernel persistente, não uma natureza que altera parâmetros por transição. Usamos uma malha uniforme com m intervalos por eixo. Cada theta está a distância coordenada até \(1/(2m)\) de um ponto eta.

Acoplando independentemente os bits de Bernstein por variáveis uniformes comuns, a TV entre os pesos é limitada por \(e=1-(1-1/(2m))^d\). Multiplicando pelos diâmetros em TV dos vértices para as distribuições iniciais e para cada linha obtemos \(d_0,d_K\); multiplicando pelo diâmetro sup das perdas obtemos \(d_c\). Para a mesma política, acople estado inicial e transições de forma maximal enquanto as trajetórias concordam e use os mesmos sorteios da política. Até o instante t a probabilidade de divergência é no máximo \(1-(1-d_0)(1-d_K)^t\). A diferença de perda esperada por etapa é limitada por esse número mais \(d_c\), truncada em 1. Portanto, uniformemente em políticas,

\[
B_H=\sum_{t<H}\beta^t\min(1,1-(1-d_0)(1-d_K)^t+d_c),\quad |J_\theta(\pi)-J_\eta(\pi)|\le B_H.
\]

O mesmo limite vale para \(|C_\theta-C_\eta|\) tomando ínfimos sobre a mesma classe. Logo \(|R_\theta-R_\eta|\le2B_H\). Para a malha G, \(V_G\le V_\Theta\le V_G+2B_H\), e qualquer certificado de malha [D,U] produz [D,min(M_H,U+2B_H)]. A política candidata da malha é válida no contínuo. A convergência teórica segue de B_H→0 em horizonte fixo; os limites computacionais atuais impedem refinamento arbitrário. Não há otimização exata sobre toda região de confiança semialgébrica da versão 1.6.23; esta extensão usa famílias multiafins em caixas completas.

## 6. Teorema: bandit simétrico, estratégia ótima comum

Dois braços, recompensa Bernoulli observada, médias \((1/2+\delta,1/2-\delta)\) ou invertidas, \(0\le\delta\le1/2\). A perda esperada é 1 menos a recompensa. O oráculo sempre escolhe o braço melhor. Transforme a recompensa Y em Z=Y para o braço A e Z=1−Y para B. Condicionalmente ao sinal do modelo, os Z são i.i.d. Bernoulli de parâmetro \(1/2+\delta\) ou \(1/2-\delta\), qualquer que seja a política previsível. Assim toda aquisição é igualmente informativa sobre o sinal e o custo imediato é minimizado pela escolha mais provável. Sob prior uniforme, a melhor resposta escolhe o sinal majoritário dos Z anteriores, sorteando em caso de empate. A razão de verossimilhança é monótona no número de sucessos; para delta=0 todos os braços são ótimos. A simetria da regra garante o mesmo regret nos dois modelos, portanto ela é minimax. Para delta=1/2 os sinais são perfeitamente informativos após uma etapa.

\[
e_t(p)=\Pr(\mathrm{Bin}(t,p)<t/2)+\tfrac12\Pr(\mathrm{Bin}(t,p)=t/2),\quad V_H(\delta)=2\delta\sum_{t=0}^{H-1}\beta^t e_t(1/2+\delta).
\]

A regra independe da magnitude delta e é minimax para cada par. Para a união contínua de pares, o menor regret máximo é exatamente \(\max_{0\le\delta\le1/2}V_H(\delta)\): a restrição a cada par fornece limite inferior, a mesma regra fornece o superior. Não é necessário supor que um prior finito sobre todos os parâmetros seja conhecido. No módulo `regret_bandit`, u=2delta. Os coeficientes de Bernstein de \(e_t((1+u)/2)\) de grau t são as probabilidades de erro condicionadas a k sinais favoráveis forçados e t−k sinais justos. Multiplicação por u, elevação de grau e soma descontada produzem os coeficientes de grau H do regret. O verificador refaz a subdivisão racional por de Casteljau e mantém a cobertura completa. O limite inferior é um parâmetro testemunha; o superior é o máximo dos coeficientes de todas as caixas finais. A aritmética racional não torna necessariamente racional o verdadeiro máximo. A implementação não pretende solucionar bandits gerais por maioria.

## 7. Teorema: crescimento raiz do horizonte na família contínua

Sem desconto, seja \(m=\lceil\sqrt H\rceil\), H≥1. Escolha \(\delta=1/(4m)\). A afinidade de Hellinger entre as duas distribuições de t sinais é \((\sqrt{1-4\delta^2})^t\). A TV é no máximo \(\sqrt{1-(1-4\delta^2)^t}\le 2\delta\sqrt t\le1/2\). O erro de Bayes sob prior uniforme é \((1-\mathrm{TV})/2\ge1/4\). Assim o regret é pelo menos \(H/(8m)\). Para o superior, erro ≤1/2 implica \(V_H(\delta)\le H\delta\); Hoeffding implica erro ≤exp(−2δ²t), e somar a série usando a integral dá \(V_H\le2\delta+1/\delta\) para δ>0. Se δ≤1/√H use a primeira desigualdade; caso contrário use a segunda e δ≤1/2. Portanto

\[
\boxed{H/(8m)\le V_H^{\mathrm{cont}}\le\min(H/2,m+1).}
\]

Em particular \(\Theta(\sqrt H)\) nessa família contínua. Trata-se de uma garantia de ordem, não uma constante assintótica ótima. Em contraste, em um bandit sem qualquer feedback, com perdas (0,1) ou (1,0), o oráculo tem custo zero. A distribuição das ações não depende do modelo. A soma dos regrets nos dois modelos é H para toda política; a mistura uniforme atinge H/2 em ambos. Assim a obstrução pode ser linear quando a informação relevante é estruturalmente inacessível.

## 8. Teorema: horizonte infinito descontado

Com catálogo fixo, sem restrições de recursos, β<1 e perdas em [0,1], toda política finita admite uma continuação. A perda acumulada do aprendiz e a perda ótima do comparador mudam, separadamente, entre 0 e \(T_H=\beta^H/(1-\beta)\) ao estender o horizonte. Logo o regret muda por no máximo T_H (não 2T_H, pois ambas as diferenças são não negativas). Tomando os ínfimos e máximos,

\[
\max(0,D_H-T_H)\le V_\infty\le\min(1/(1-\beta),U_H+T_H).
\]

A extensão fornece intervalos com largura controlada por truncamento e pelo gap finito. A forma normalizada multiplica por 1−β. Não se infere convergência para custo médio sem hipóteses adicionais. O módulo não trata restrições de orçamento infinito nem controle não estacionário adversarial.

## 9. Referências e delimitação

- Lattimore, T.; Szepesvári, C. *Bandit Algorithms*. Cambridge University Press, 2020. Regret esperado, minimax e limites de bandits. https://tor-lattimore.com/downloads/book/book.pdf
- Lattimore, T.; Szepesvári, C. *An Information-Theoretic Approach to Minimax Regret in Partial Monitoring*. COLT, PMLR 99, 2019. https://proceedings.mlr.press/v99/lattimore19a.html
- A dualidade de jogos finitos, a programação dinâmica de Bellman e as desigualdades de Hoeffding e de Hellinger são instrumentos clássicos. As provas acima são autocontidas quanto às reduções específicas, salvo esses resultados conhecidos. Não se reivindica originalidade bibliográfica sem revisão externa.

## 10. Implementação e reprodução

- `regret_contract.py`: validação, Bellman racional, oráculos, avaliação e verificação dos certificados; usa o contrato de POMDP da 1.6.23.
- `regret.py`: geração de colunas com SciPy/HiGHS, perfis e desconto infinito.
- `regret_continuous.py`: interpolação multiafim, cobertura e cota uniforme.
- `regret_bandit.py`: fórmulas e certificados de Bernstein para bandits simétricos, cotas de crescimento.
- `regret_benchmark.py`: controles sintéticos.
- `tests/test_regret.py`: testes independentes de enumeração, igualdade analítica, adulteração, serialização, refinamento e comparação entre módulos.

Exemplo:
```python
from mobs.regret import minimax_regret
from mobs.regret_benchmark import coin
from mobs.verify import verify_job
job = minimax_regret([coin('3/4'), coin('1/4')], 4, compare_open_loop=True)
r = verify_job(job)
assert r['bounds'][0] == r['bounds'][1]
print(r['bounds'], r['open_loop_bounds'])  # [37/64,37/64], [1,1]
```

`policy = job['subproblems']['0,1']['adaptive']` contém `policies`, `weights`, `prior`. Cada nó da árvore é `[indice_da_acao, filhos_por_observacao]`, terminal `null`. Sortear a árvore uma vez segundo os pesos, não a cada decisão. O prior é adversarial e não deve ser usado como distribuição do modelo verdadeiro durante execução. O parâmetro `rounds` limita a geração de colunas; `tol` permite interromper sem fechar igualdade. Use `python -m mobs run examples/regret.json --out regret_result.json` e `python -S -m mobs.verify regret_result.json`.

Limites: até 64 modelos e 12 etapas sob limite explícito de trabalho Bellman, 8 modelos nos perfis integrais, 128 rodadas, 256 colunas na verificação, até 3 parâmetros e 64 pontos na malha. Bandit simétrico fixo até 256 etapas, contínuo até 64 etapas e 2048 subdivisões, cotas de ordem até 10^12 etapas. O verificador reexecuta Bellman exato e a subdivisão em vez de conferir somente um certificado de tamanho polinomial. Não resolve minimização de regret geral em POMDPs desconhecidos arbitrários, nem regret de alta probabilidade, adversário adaptativo de kernels, regret dinâmico não estacionário ou complexidade ótima universal. O código usa apenas feedback observável declarado e exige perdas especificadas por modelo, não as estima automaticamente. Validação sintética não equivale a reprodução científica externa.
