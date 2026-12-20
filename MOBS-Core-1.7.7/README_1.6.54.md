# MOBS — Minimax Obstruction Benchmark Suite

**Fundamentos matemáticos e certificação computacional dos limites da recuperação de informação, da aprendizagem e da decisão sob incerteza.**

![Versão](https://img.shields.io/badge/vers%C3%A3o-1.6.54-blue)
![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB)
![Testes](https://img.shields.io/badge/testes-2241%20acumulados-brightgreen)
![Estágio](https://img.shields.io/badge/est%C3%A1gio-pesquisa-orange)

O MOBS é uma biblioteca de pesquisa independente de domínio, fundamentada na **Teoria Matemática dos Perfis de Obstrução Minimax**. Seu objetivo é investigar quais limites decorrem da estrutura da informação disponível, independentemente da escolha de um estimador ou algoritmo particular, dentro de um modelo matemático explicitamente especificado.

O projeto reúne teoria minimax, geometria convexa, otimização combinatória, processos estocásticos, robustez distribucional, aprendizagem sequencial e certificação racional. Trabalha com matrizes estocásticas, kernels condicionais, representações, funções de perda, políticas de aquisição e classes de incerteza. Os benchmarks de referência são abstratos e sintéticos.

[Fundamentação](#fundamentação-matemática) · [Funcionalidades](#funcionalidades) · [Instalação](#instalação) · [Exemplos](#exemplos) · [Certificação](#certificação-e-reprodutibilidade) · [Documentação](#documentação-matemática) · [Limitações](#escopo-científico-e-limitações)

## Por que MOBS?

Um erro de recuperação pode decorrer de um algoritmo inadequado ou da insuficiência da própria informação disponível. Melhorar o algoritmo nem sempre resolve o segundo problema. O MOBS procura distinguir essas situações por meio de limites sobre classes inteiras de estimadores e políticas admissíveis.

As questões de pesquisa incluem:

- **Recuperabilidade:** qual é o menor erro garantível no pior cenário?
- **Obstrução coletiva:** quanto da dificuldade global é invisível em análises de pequenas subfamílias?
- **Capacidade representacional:** que informação precisa ser preservada por uma representação compartilhada?
- **Aquisição e exploração:** quais observações devem ser adquiridas, em que ordem e sob quais restrições de recursos?
- **Robustez e aprendibilidade:** o que permanece recuperável quando o kernel é desconhecido, muda no tempo ou reage ao agente?
- **Decisão sequencial:** quanto desempenho se perde durante a aprendizagem e qual é a probabilidade de perdas extremas?

## Fundamentação matemática

### Risco minimax e perfis de obstrução

Seja $K$ uma matriz estocástica, com cenários $i\in I=\{1,\ldots,n\}$ e resultados observáveis $v$. Dados alvos escalares $g_i$ e escalas positivas $s_i$, a perda absoluta normalizada de um decodificador $a$ é

$$
L_i(a)=\frac{1}{s_i}\sum_v K_{iv}|a_v-g_i|.
$$

Para uma subfamília não vazia $J\subseteq I$, define-se

$$
\mathcal S_J(K)=\inf_a\max_{i\in J}L_i(a).
$$

O **perfil cardinal de obstrução minimax** descreve a dificuldade de compartilhar uma única regra de recuperação entre cenários:

$$
\mathfrak O_k(K)=\max_{1\le |J|\le k}\mathcal S_J(K),\qquad 1\le k\le n.
$$

A ordem crítica de saturação e o excesso coletivo (para $n\ge2$) são

$$
\kappa=\min\{k:\mathfrak O_k=\mathfrak O_n\},\qquad
\Delta_{\mathrm{col}}=\mathfrak O_n-\mathfrak O_2.
$$

Uma obstrução coletiva aparece quando a recuperação em conjunto é mais difícil do que a análise pareada permite perceber. Isso não significa que qualquer problema de recuperação tenha necessariamente excesso coletivo positivo.

Na classe estática escalar sob perda absoluta, vale a lei cardinal

$$
\mathfrak O_k\ge\frac{k-1}{\ell-1}\mathfrak O_\ell,
\qquad 2\le k\le\ell\le n.
$$

O núcleo estende essa investigação a perdas vetoriais, hipergráficos ponderados, perfis esparsos e algoritmos parametrizados por estrutura combinatória.

### Aquisição adaptativa e ambiguidade

Em processos de decisão parcialmente observáveis, a informação futura depende das ações escolhidas a partir do histórico disponível. Para uma classe de políticas admissíveis $\Pi_J$ e uma classe de kernels $\mathcal U$, consideramos

$$
V_{\mathcal U}(J)=\inf_{\pi\in\Pi_J}\max_{i\in J}\sup_{M\in\mathcal U}R_i(\pi,M),
\qquad
\mathfrak A_k=\max_{1\le |J|\le k}V_{\mathcal U}(J).
$$

Em classes com menu finito comum de $q$ planos de aquisição, dimensão de recuperação $r$ e perdas convexas, sob as hipóteses dos respectivos teoremas, obtêm-se leis binomiais da forma

$$
\mathfrak A_k\ge
\frac{\binom{k-1}{d-1}}{\binom{\ell-1}{d-1}}\mathfrak A_\ell,
\qquad d\le k\le\ell\le n,\qquad d=q(r+1).
$$

Para L1 separável, o limiar pode ser reduzido a $d=2q$. As condições de validade incluem estrutura comum de aquisição e, para a forma multiplicativa pura, ausência de restrições adicionais de custo esperado por cenário. Há extensões para horizonte infinito sem desconto com menus finitos de aquisição, além de correções duais para certas restrições de recursos. Consulte as demonstrações, em vez de aplicar a lei indiscriminadamente a qualquer processo.

### Aprendizagem, regret e risco de cauda

A aprendizagem introduz incerteza sobre os próprios kernels. O MOBS distingue identificação observacional, estimação estrutural e recuperação de estados ocultos. Modelos distintos podem ser observacionalmente equivalentes, ainda que suas dinâmicas internas sejam diferentes.

Para uma perda acumulada aleatória $Z_i^H(\pi)$, o comparador que conhece o modelo, mas respeita as mesmas restrições de informação e aquisição, possui custo esperado ótimo

$$
C_i^H=\inf_{\pi'}\mathbb E_i[Z_i^H(\pi')].
$$

O regret esperado é $\mathbb E_i[Z_i^H(\pi)]-C_i^H$. A extensão probabilística considera também $R_i^H(\pi)=Z_i^H(\pi)-C_i^H$ e resolve, para o limiar $u$,

$$
T_H(u;J)=\inf_\pi\max_{i\in J}\Pr_i(R_i^H(\pi)>u),
\qquad
Q_H(\alpha;J)=\inf\{u:T_H(u;J)\le\alpha\}.
$$

Assim, limites de esperança, probabilidades de excedência e quantis são tratados como problemas distintos. Para adversários endógenos, o regret contrafactual avalia políticas diferentes diante da mesma regra causal adversarial, não diante de uma trajetória congelada de kernels.

### Regret probabilístico endógeno

Uma regra causal adversarial pode reagir à ação corrente ou ao histórico, e opcionalmente observar o estado físico. O regret probabilístico compara a perda realizada com o oráculo contrafactual esperado, ou com uma execução independente de uma política esperadamente ótima sob a mesma regra. A escolha de desempate do oráculo também pode ser adversarial. A extensão enumera representantes causais preservando os ramos possíveis para qualquer plano, certifica as leis completas de perdas e usa uma relaxação global quando a enumeração é interrompida. Inclui cauda estrita, excesso esperado, quantis, perfis de regimes, CVaR estático e extensão infinita descontada para o oráculo esperado. No lock-in reativo, mesmo sem mudanças posteriores, a probabilidade minimax de regret de ordem $H$ é $1-1/m$ para $m$ ações iniciais.

### Acoplamentos contrafactuais

Para duas execuções diante da mesma regra causal, as distribuições marginais das perdas não identificam a distribuição da diferença. O módulo calcula extremos exatos de cauda, excesso esperado e média por transporte racional, compara transporte terminal irrestrito com transporte bilateral causal, independência e ruído uniforme compartilhado, e certifica extremos de CVaR terminal por ordem convexa. A otimização de políticas inclui quantis, perfis e ambiguidade de transporte por par de planos. Essa ambiguidade não impõe coerência de uma única função estrutural desconhecida em todos os mundos.

### Otimização de CVaR

Para massa de cauda $\alpha\in(0,1]$, o CVaR é

$$
\rho_\alpha(R)=\min_\eta\{\eta+\alpha^{-1}\mathbb E(R-\eta)_+\}.
$$

O MOBS distingue o pior CVaR por cenário do pior CVaR sobre misturas de modelos. Neste último, um único limiar deve ser compartilhado entre todos os modelos. A mistura das leis de perda ocorre antes de calcular o CVaR, não pela média dos CVaRs das políticas determinísticas. O solucionador usa busca de limiares, jogos lineares auxiliares e certificados de cobertura racional; inclui CVaR de perdas ou regret, perfis, versões contínuas, não estacionárias e descontadas.

```python
from mobs.cvar import minimax_cvar
from mobs.cvar_benchmark import mixture_gap_models
from mobs.verify import verify_job

job = minimax_cvar(mixture_gap_models(), 1, alpha="1/2",
                  aggregation="mixture", profile=True)
print(verify_job(job)["bounds"])  # [Fraction(3, 8), Fraction(3, 8)]
```

### Garantias probabilísticas sem desconto

O cruzamento minimax de fronteiras $T_H(b;J)$ investiga a probabilidade de exceder um limite de regret em qualquer prefixo até $H$. Para controladores finitos, certificados de deriva e concentração martingal fornecem limites simultâneos para todo horizonte positivo, sob as hipóteses explicitadas. A família simétrica de bandits admite uma política de maioria com taxa uniforme sublinear; estados absorventes raros e lock-in causal demonstram que essa propriedade não é universal.

```python
from mobs.undiscounted import anytime_regret, undiscounted_bandit
from mobs.regret_benchmark import coin
from mobs.verify import verify_job

job = anytime_regret([coin('3/4'), coin('1/4')], 4, ['1/2'] * 4,
                      compare_open_loop=True)
print(verify_job(job)['bounds'])  # [Fraction(1, 4), Fraction(1, 4)]

rate = undiscounted_bandit([100, 10_000, 1_000_000])
print(verify_job(rate)['upper_bounds'])
```

Consulte [a fundamentação matemática](docs/REGRET_SEM_DESCONTO.md) e [os exemplos executáveis](examples/undiscounted.json).

### Síntese de controladores em horizonte ilimitado

A síntese sobre controladores com memória finita e probabilidades em malhas racionais utiliza o produto do estado físico com a memória. Avalia custo médio, desconto normalizado, violação de segurança, cauda assintótica e regret médio ou probabilístico. Otimiza a mistura privada inicial e a aleatorização interna, distingue catálogos persistentes de switching com adversário informado e certifica a cobertura de malhas. A relaxação plenamente observável pode provar optimalidade mesmo sobre políticas irrestritas em casos particulares. A síntese de potenciais busca o menor gap de deriva e obtém limites uniformes de regret quando as condições são satisfeitas. Não se afirma decidibilidade geral de POMDPs de horizonte infinito.

```python
from mobs.controller_synthesis import synthesize_controller, synthesize_uniform
from mobs.nonstationary_benchmark import mode_catalog
from mobs.verify import verify_job

M = mode_catalog()
job = synthesize_controller(M, memory=2, objective='average')
print(verify_job(job)['bounds'])  # [0, 0]
certificate = synthesize_uniform(M, memory=2)
print(verify_job(certificate)['uniform_certificate']['upper_bounds'])  # [1, 1, 1]
```

Consulte [a fundamentação matemática](docs/SINTESE_CONTROLADORES_HORIZONTE_ILIMITADO.md) e [os exemplos executáveis](examples/controller_synthesis.json).

## Funcionalidades

**Fatorações causais:** `causal_factor_audit`, `causal_factor_profile`, `causal_factor_bounds`, `causal_factor_game`, `causal_factor_linear`, `causal_factor_relaxation`, `causal_factor_evaluate` e `causal_factor_separation`. Ver [contrato completo](docs/FATORACOES_CAUSAIS_INDEPENDENCIAS_LATENTES.md).

**Síntese conjunta:** `joint_structural`, `joint_structural_discounted`, `joint_structural_reset_average`, `joint_structural_reset_discounted`, `joint_structural_average_bounds` e `joint_structural_profile`. Ver [contrato completo](docs/SINTESE_CONJUNTA_POLITICAS_MECANISMOS.md).

A otimização global contínua sem desconto utiliza estratificação de suportes e florestas racionais, incluindo detecção de não atingimento e CVaR de ganhos limites.

| Área de pesquisa | Capacidades implementadas |
| --- | --- |
| Perfis minimax | Risco global, perfis cardinais, ordem crítica, excesso coletivo e discordância pareado/global |
| Geometria da recuperação | Perdas escalares, vetoriais poliédricas, L1, L∞, perdas convexas suaves e L2 nos contratos suportados |
| Representação e capacidade | Codificadores estocásticos compartilhados, múltiplas funções, fases e otimização global certificada |
| Estrutura combinatória | Seleção de observações, intervenções idealizadas, hipergrafos, perfis esparsos por posto e decomposições de largura de árvore |
| Topologia | Nervos de compatibilidade, filtrações e homologia persistente |
| Aquisição e recursos | Políticas adaptativas, parada, estados ocultos variáveis, orçamento rígido e restrições de custo esperado |
| Robustez distribucional | Catálogos persistentes, ambiguidade retangular e não retangular, TV, Wasserstein-1 e divergência KL |
| Geometria da incerteza | Famílias polinomiais multidimensionais, limites de Bernstein, matrizes de Gram e certificados de positividade sobre domínios semialgébricos |
| Horizonte infinito | Risco descontado, controladores de memória finita, custo médio robusto, ganho e viés, distinção entre regimes Abel e Cesàro |
| Aprendizagem ativa | Identificação de catálogos, desenho experimental maximin, exploração contínua, confiança sequencial e replanejamento |
| Estimação de POMDPs | Kernels conjuntos finitos livres, EM com limites globais, classes de ordem desconhecida, equivalência observacional e posto preditivo |
| Aprendizagem não estacionária | Orçamentos de mudança e deriva, filtragem de regimes, estimação temporal, suavização, previsão e rastreamento minimax |
| Detecção de mudanças | Limites de impossibilidade, detecção minimax ativa, hipóteses nulas permutáveis, testes condicionais e varredura sequencial |
| Regret | Regret esperado, dinâmico, descontado e contrafactual em jogos endógenos finitos |
| Alta probabilidade | Distribuições de perdas ocultas, probabilidade de excedência, excesso esperado, quantis robustos e concentração martingal |
| Regret probabilístico endógeno | Leis de perda contrafactual, desempate do oráculo, cauda e quantis minimax, CVaR causal, perfis e limites de truncamento |
| Acoplamentos contrafactuais | Transporte racional primal-dual, extremos de CVaR terminal, Bellman bicausal, ruído compartilhado, regret e quantis robustos |
| Síntese de controladores | Enumeração global de memória limitada, malhas estocásticas, segurança, caudas assintóticas, perfis de memória e cardinais, síntese de potenciais e switching informado |
| Otimização global contínua sem desconto | Cobertura exata por suportes, florestas de Markov, subdivisão racional e extremos não atingidos |
| Regret sem desconto | Cruzamento minimax de fronteiras, quantis do máximo de regret médio, cotas uniformes por potenciais, taxas de bandits simétricos |
| CVaR | Otimização estática de perda e regret; critérios por cenário e misturas adversariais, busca sobre limiares com cobertura certificada, perfis cardinais, deriva exógena e ambiguidade contínua |
| CVaR dinâmico aninhado | Risco condicional em árvores e POMDPs finitos, loterias iniciais, perfis, MDPs retangulares e certificados descontados e de ganho médio escalar |
| Comparadores aleatórios ilimitados | Ganhos recorrentes, transporte bicausal, quantis, CVaR assintótico, fronteiras uniformes e síntese minimax de memória limitada |

As extensões são modulares. A presença de duas funcionalidades não significa que sua combinação geral já esteja disponível.

## Instalação

Requisitos: Python 3.11 ou superior. As dependências diretas do solucionador são `numpy==2.3.5` e `scipy==1.17.0`, conforme [pyproject.toml](pyproject.toml).

Na raiz do repositório clonado ou da distribuição extraída:

```bash
python -m venv .venv
source .venv/bin/activate  # Linux / macOS
python -m pip install .
python -m mobs --help
```

No Windows (PowerShell), use `.venv\Scripts\Activate.ps1` para ativar o ambiente. Alternativamente, se estiver utilizando a distribuição que contém o wheel:

```bash
python -m pip install dist/mobs_minimax-1.6.53-py3-none-any.whl
```

A compatibilidade das dependências fixadas com a versão específica de Python e a plataforma deve ser verificada na instalação. O verificador pode ser executado diretamente da raiz do código-fonte sem NumPy ou SciPy.

## Exemplos

### 1. Uma obstrução coletiva invisível aos pares

Três cenários, dois resultados observáveis e uma tolerância de $2/5$:

```python
from mobs.engine import audit
from mobs.verify import verify_job

K = [["1/2", "1/2"], [1, 0], [0, 1]]
g = [0, 1, 1]

job = audit(K, g, mode="full", threshold="2/5")
r = verify_job(job)["summary"]

print([tuple(map(str, level)) for level in r["profile"]])
print(r["kappa"], r["discordance"])
```

```text
[('0', '0'), ('1/3', '1/3'), ('1/2', '1/2')]
3 certified
```

Cada par admite risco de no máximo $1/3$, mas o risco global é $1/2$. O excesso coletivo é $1/6$. Uma auditoria limitada a pares não detectaria a violação da tolerância global.

### 2. Regret minimax de alta probabilidade

Dois modelos de bandit com médias intercambiáveis e quatro decisões:

```python
from mobs.regret_benchmark import coin
from mobs.tail_regret import tail_regret, quantile_regret
from mobs.verify import verify_job

models = [coin("3/4"), coin("1/4")]

tail = tail_regret(models, 4, threshold="1/2", compare_open_loop=True)
quantile = quantile_regret(models, 4, alpha="1/4")

print(tuple(map(str, verify_job(tail)["bounds"])))
print(tuple(map(str, verify_job(quantile)["bounds"])))
```

```text
('1/4', '1/4')
('1/2', '1/2')
```

O primeiro resultado certifica uma probabilidade minimax de excedência de 25% para regret estritamente superior a $1/2$. O segundo certifica o quantil minimax de 75% igual a $1/2$, no modelo de perdas declarado pelo controle.

### 3. Execução por linha de comando

```bash
python -m mobs run examples/jobs.json --out resultado.json
python -m mobs.verify resultado.json

python -m mobs run examples/tail_regret.json --out resultado_cauda.json
python -S -m mobs.verify resultado_cauda.json
```

Os arquivos em [examples/](examples/) utilizam o protocolo JSON `mobs-1.0`. A CLI também permite auditoria de tabelas CSV e importação de contagens. Use nomes de saída novos para não sobrescrever referências existentes. Os formatos e contratos estão em [docs/NUCLEO.md](docs/NUCLEO.md).

### Acoplamento contrafactual

```python
from fractions import Fraction
from mobs.counterfactual import counterfactual_transport, counterfactual_process
from mobs.counterfactual_benchmark import delayed_randomness
from mobs.verify import verify_job

B = [[0, "1/2"], [1, "1/2"]]
assert verify_job(counterfactual_transport(B, B))["bounds"] == [0, Fraction(1, 2)]
left, right = delayed_randomness()
print(verify_job(counterfactual_process(left, right))["couplings"])
```

Mais exemplos em [examples/counterfactual.json](examples/counterfactual.json) e [documentação matemática](docs/ACOPLAMENTOS_CONTRAFACTUAIS.md).

## Certificação e reprodutibilidade

A arquitetura separa a produção de candidatos da verificação matemática. Dependendo do módulo, o solucionador utiliza programação linear, programação dinâmica, EM, geração de testemunhas, relaxações ou subdivisão. O verificador reconstrói os limites a partir dos dados e certificados, em aritmética racional nos contratos suportados.

```mermaid
flowchart TD
    A[Modelo, perdas e restrições] --> B[Solucionador]
    B --> C[Política candidata e testemunhas]
    C --> D[Verificador racional]
    A --> D
    D --> E[Limites certificados]
    E --> F[Perfil, diagnóstico ou garantia]
```

Para um problema de minimização, o contrato é da forma $D\le V^\star\le U$. A igualdade $D=U$ certifica o ótimo dentro do modelo especificado. Quando a busca não fecha o intervalo, o MOBS preserva a incerteza em vez de declarar optimalidade indevida. Alguns módulos também verificam inviabilidade, identidades algébricas ou desigualdades estatísticas.

### CVaR dinâmico aninhado

A avaliação condicional de risco é composta por etapa, com distinção explícita entre filtração física e observável. O módulo sintetiza árvores de política em catálogos finitos, loterias iniciais sob mapa de risco separado, perfis cardinais e trajetórias exógenas não estacionárias. Para MDPs plenamente observáveis, resolve ambiguidade retangular por escolha ou mistura de linhas, com certificados de horizonte descontado e de ganho médio escalar.

```python
from mobs.nested_cvar import nested_cvar
from mobs.nonstationary_benchmark import mode_catalog
from mobs.verify import verify_job
job = nested_cvar(mode_catalog(), horizon=2, alpha="1/2", mix=True)
print(verify_job(job)["bounds"])  # [1/2, 1/2]
```

Consulte [a fundamentação matemática](docs/CVAR_DINAMICO_ANINHADO.md) e [os exemplos](examples/nested_cvar.json). A classe de políticas e a filtração de risco devem ser declaradas; a extensão não resolve POMDPs infinitos irrestritos.

### Comparadores aleatórios em horizonte ilimitado

```python
from mobs.random_comparator import random_comparator_limit
from mobs.random_comparator_benchmark import simultaneous, delayed
from mobs.verify import verify_job

r = verify_job(random_comparator_limit(simultaneous(), delayed()))
print(r["causal_maximum"]["bounds"])  # [1/4, 1/4]
```

A distribuição do regret médio limite depende do acoplamento das classes recorrentes. A síntese opera em menus finitos e a garantia uniforme exige potenciais de Poisson com ganhos constantes. Consulte [fundamentação matemática](docs/COMPARADORES_ALEATORIOS_HORIZONTE_ILIMITADO.md) e [exemplos](examples/random_comparator.json).

### Comparadores endógenos em horizonte infinito

Regras causais determinísticas ou estocásticas de memória finita reagem aos históricos próprios do agente e do comparador. A cadeia aumentada preserva as perdas realizadas e permite sintetizar loterias minimax de controladores em menus finitos, avaliar regret médio e descontado, quantis, perfis de regras, CVaR e fronteiras para pares fixos. A enumeração de classes determinísticas limitadas é certificada integralmente ou rejeitada. Não se afirma optimalidade sobre transdutores estocásticos contínuos ou políticas com memória arbitrária. Consulte [fundamentação matemática](docs/COMPARADORES_ENDOGENOS_HORIZONTE_INFINITO.md) e [exemplos](examples/infinite_endogenous.json).

### Acoplamentos estruturais multi-mundo coerentes

Uma lei sobre tabelas de resposta simultâneas preserva marginais e restrições conjuntas. O módulo certifica incompatibilidade por discrepância minimax, perfis cardinais, extremos lineares e CVaR, e jogos estáticos com uma lei comum. Autômatos contrafactuais compartilham uma tabela por etapa; são avaliados ganhos recorrentes, risco descontado, mecanismos persistentes e relaxação retangular. A cobertura racional do politopo fornece limites globais sobre a classe contínua de leis iid fixas descontadas. O adaptador endógeno exige regras e controladores determinísticos. Consulte [a fundamentação matemática](docs/ACOPLAMENTOS_ESTRUTURAIS_MULTI_MUNDO.md) e [os exemplos executáveis](examples/structural_multiworld.json).

### Otimização global contínua sem desconto

O módulo otimiza o custo médio de horizonte ilimitado de leis estruturais fixas em um politopo contínuo. A enumeração racional de vértices e suportes, os polinômios de florestas de Markov e os envelopes de Bernstein, simpliciais e logarítmicos separam as fronteiras singulares do interior de cada carta. Os critérios incluem custo por etapa, função de ganhos limites e CVaR do ganho limite. O resultado distingue ínfimo e supremo, testemunhas factíveis e atingimento certificado.

```python
from mobs.global_average import parametric_global_average
from mobs.global_average_benchmark import nonattainment
from mobs.verify import verify_job
r = verify_job(parametric_global_average(*nonattainment()))
print(r['minimum'], r['minimum_attainment'])  # [0, 0], not_attained
```

Consulte [a fundamentação matemática](docs/OTIMIZACAO_GLOBAL_CONTINUA_SEM_DESCONTO.md) e [os exemplos](examples/global_average.json). A otimização é sobre a classe contínua inteira declarada, mas pode devolver intervalos ou rejeitar instâncias acima dos limites de recursos. Não confundir uma solução certificada como ínfimo com uma lei que a atinge.

### Acoplamentos estruturais com dependência temporal irrestrita

A lei dos tipos de resposta pode depender de todo o histórico, com três contratos distintos: marginais por instante, estacionariedade estrita e preservação condicional. A enumeração completa de palavras e a extensão estacionária de blocos certificam objetivos prefixais e limites descontados, sem hipótese de ordem de Markov. Para custo médio esperado, a relaxação de ocupação no autômato de mapas, testemunhas periódicas e fontes explícitas fornecem limites; no contrato condicional, a enumeração completa de seletores de vértices pode certificar optimalidade sobre históricos arbitrários. O teste de cociclo binário restringe fontes estacionárias sem hipóteses de mistura. A auditoria de eventos de defasagem identifica incompatibilidades coletivas.

```python
from mobs.temporal_structural import temporal_structural_average
from mobs.temporal_structural_benchmark import lag
from mobs.verify import verify_job
r = verify_job(temporal_structural_average(*lag(), period=2))
print(r["minimum"], r["maximum"])  # [0, 0], [1, 1]
```

Consulte [a fundamentação matemática](docs/ACOPLAMENTOS_ESTRUTURAIS_DEPENDENCIA_TEMPORAL.md) e [os exemplos](examples/temporal_structural.json). O custo médio pode não convergir para fontes arbitrárias; os certificados de média referem-se aos pontos de acumulação da média esperada.

### Fatorações causais com independências latentes

DAGs causais discretos, fontes exógenas independentes, tipos de resposta e intervenções multi-mundo. A extensão compila momentos e independências condicionais em polinômios, verifica d-separação no DAG expandido e certifica limites por subdivisão de produtos de simplexes. Inclui auditoria, perfis cardinais, esperança, condicionamento com positividade, CVaR, jogos minimax e reduções lineares explícitas. A relaxação de dependência arbitrária não é confundida com o modelo fatorado.

Consulte [a fundamentação matemática](docs/FATORACOES_CAUSAIS_INDEPENDENCIAS_LATENTES.md) e [os exemplos](examples/causal_factor.json). A independência e as cardinalidades latentes são hipóteses declaradas, não inferidas automaticamente.

### Síntese conjunta de políticas e mecanismos estruturais

A nova extensão enumera árvores locais de histórico completo, incluindo coordenação privada inicial entre mundos, e otimiza leis prefixais convexas ou mecanismos iid contínuos e fatorados. Distingue síntese cooperativa, minimax determinístico e aleatorizado e o valor de conhecer o mecanismo. Usa certificados LP e cobertura racional de simplexes, com Bernstein para segmentos. O truncamento descontado cobre políticas infinitas sem limite fixo de memória; a síntese sem desconto é certificável em sistemas regenerativos e recebe limites por blocos nos contratos marginal e condicional gerais. Não equivale à solução universal de POMDPs infinitos. Consulte [fundamentação matemática](docs/SINTESE_CONJUNTA_POLITICAS_MECANISMOS.md) e [exemplos](examples/joint_structural.json).

### Síntese irrestrita sob adversários endógenos reativos

O módulo `mobs.reactive_history` inclui separação exata de risco de cauda de perdas acumuladas, regret esperado contra regras causais reexecutadas, políticas completas de histórico, extensão descontada, cotas por blocos, redução regenerativa sob contratos explícitos e jogos plenamente observáveis com certificados de resíduo. A compilação multi-mundo mantém uma única lei estrutural a cada etapa e políticas baseadas em observações locais. O teorema da palavra secreta estabelece regret médio assintótico unitário em uma classe com apenas um estado físico e memória adversarial ilimitada. Reinicialização física não implica reinicialização adversarial. Consulte [fundamentação matemática](docs/SINTESE_IRRESTRITA_ADVERSARIOS_ENDOGENOS_REATIVOS.md) e [exemplos](examples/reactive_history.json). Não se afirma síntese universal de regret médio sob informação parcial nem CVaR contrafactual geral.

### CVaR minimax de trajetórias conjuntas ilimitadas

O módulo `mobs.joint_cvar` distingue a soma das discrepâncias por etapa da discrepância entre perdas acumuladas, incluindo diferença assinada. Otimiza CVaR estático sob leis estruturais reativas comuns, com distinção entre regras puras de vértices e misturas adversariais. Certifica prefixos por separação exata, priors e cobertura de limiares; fornece cotas descontadas para políticas infinitas, limites médios por blocos, redução regenerativa para custos aditivos e avaliação exata de ganhos autônomos multiclasse. Não equivale a CVaR aninhado nem a regret probabilístico frente a um oráculo reotimizado irrestrito. Consulte [fundamentação matemática](docs/CVAR_MINIMAX_TRAJETORIAS_CONJUNTAS.md) e [exemplos](examples/joint_cvar.json).

### Fatorações causais dinâmicas gerais

Fontes primitivas independentes como processos completos, com memória própria, tabelas periódicas e parâmetros reutilizados; equações estruturais acíclicas dentro de cada fatia e feedback entre fatias; intervenções locais e evidências contrafactuais. As probabilidades de prefixo são polinômios certificados por leis de Bernstein ou envelopes de variação total. A extensão otimiza médias, probabilidades condicionais, CVaR, perfis e jogos em menus; avalia cadeias induzidas fixas e integra a otimização contínua sem desconto quando o kernel é afim em um bloco. Consulte [fundamentação e contrato](docs/FATORACOES_CAUSAIS_DINAMICAS_GERAIS.md) e [exemplos](examples/dynamic_causal.json).

### Decisão algébrica exata multidimensional

`mobs.exact_real` fornece decisão de fórmulas polinomiais sobre os reais, testemunhas algébricas, verificação de quantificadores alternados, isolamento racional de Sturm, certificação de extremos atingidos/não atingidos e bissecção exata. A compilação dos SCMs dinâmicos inclui factibilidade, auditoria, perfis numéricos, CVaR, condicionamento e testes de limiar robusto com quantificadores. A nova camada delega decisão multivariada ao Z3 nativo (4.13.3.0 na referência); as táticas quantificadas podem retornar `unknown`, e não são uma CAD completa própria. A verificação reexecuta o backend e não constitui prova de UNSAT independente dele. Em Linux, instale `libz3-4` ou equivalente; alternativamente use o extra `algebraic` em um ambiente Python comum. Para `python -S -m mobs.verify` é necessária a biblioteca nativa visível no sistema. O isolamento de Sturm e os verificadores anteriores continuam racionais. Consulte [fundamentação e contrato](docs/DECISAO_ALGEBRICA_EXATA_MULTIDIMENSIONAL.md) e [exemplos](examples/exact_real.json).

### Identificação automática de ótimos algébricos

`mobs.automatic_algebraic` descobre extremos sem polinômio candidato ou intervalo fornecido. Combina reconstrução racional, projeção por resultantes (SymPy opcional), modelos quantificados, enumeração de polinômios inteiros e isolamento de Sturm. Verifica optimalidade, atingimento ou aproximação construtiva por caminhos (inclusive no infinito); retorna intervalo ou `unknown` quando não fecha. Integra valores minimax quantificados e perfis causais dinâmicos. O resultado de independência latente `1−√3/2` é agora descoberto automaticamente. O teorema de identificação geral pressupõe decisão completa de corpos reais fechados e ausência de limites; a implementação tem limites explícitos e utiliza Z3. Corrigimos o backend quantificado para evitar a tática experimental `qe_nonlinear`, que apresentou resposta incorreta em um controle de ínfimo irracional. A configuração conservadora preservou os 29 trabalhos algébricos anteriores. Consulte [fundamentação matemática](docs/IDENTIFICACAO_AUTOMATICA_OTIMOS_ALGEBRICOS.md) e [exemplos](examples/automatic_algebraic.json).

### Eliminação de quantificadores por CAD própria

`mobs.cad` implementa projeção completa por coeficientes e subresultantes de truncações, fechamento por derivadas, levantamento com amostras algébricas exatas, propagação de quantificadores e fórmula final sem quantificadores em sinais polinomiais. Suporta nulificação e queda de grau, extração automática de extremos atingidos ou não, perfis de compatibilidade e integração com SCMs e jogos causais. Não invoca Z3 na rota CAD; usa SymPy 1.14.0 para aritmética algébrica e o isolamento racional de Sturm existente. A completude é do algoritmo sem limites; o contrato computacional admite `unknown` e não constitui prova formal independente. Instale `.[cad,projection,algebraic]` para a referência acumulada. Consulte [fundamentação matemática](docs/ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md) e [exemplos](examples/cad.json).

### Certificados independentes de inviabilidade

`mobs.infeasibility` acrescenta identidades racionais de Positivstellensatz, Farkas, matrizes de Gram PSD verificadas por complementos de Schur, tratamento exato de estritos/não igualdade, cobertura booleana e refutação de limites racionais ou algébricos. A descoberta pode usar LP numérico com reconstrução racional ou enumeração exata de suportes; a verificação de identidades e testemunhas requer apenas a biblioteca padrão. Quantificadores alternados utilizam reprodução da CAD própria, com SymPy, sem Z3. A ausência de prova resulta em `unknown`; não implica factibilidade. Consulte [fundamentação matemática](docs/CERTIFICADOS_INVIABILIDADE_INDEPENDENTES_Z3.md), [exemplos](examples/infeasibility.json) e [pacote portátil](infeasibility_portable.json). A [migração separada](infeasibility_migration.json) reproduz os onze trabalhos históricos de decisão de topo, sem reexecutar o Z3 e sem alterar os trabalhos históricos.

### Otimização assintótica de kernels polinomiais gerais

`mobs.polynomial_average` estende a otimização contínua sem desconto a transições, distribuições iniciais e recompensas polinomiais multivariadas em domínios semialgébricos. Decompõe o suporte por CAD, resolve simbolicamente sistemas estacionários e de absorção, compila riscos racionais por partes e elimina parâmetros para obter o conjunto de valores, extremos algébricos, atingimento e regiões ótimas. Admite critérios de média de etapa, esperança, excedência estrita, excesso e CVaR do ganho limite; integra SCMs dinâmicos com múltiplos fatores e reutilização de parâmetros. A nova rota usa SymPy e a CAD própria, sem Z3; exceder limites pode retornar `unknown`, sem declarar extremos globais. Consulte [fundamentação matemática](docs/OTIMIZACAO_ASSINTOTICA_KERNELS_POLINOMIAIS.md) e [exemplos](examples/polynomial_average.json).

### Otimização assintótica simultânea de políticas e parâmetros

`mobs.policy_parameter` integra síntese contínua de controladores estocásticos de memória finita e otimização de mecanismos polinomiais fixos. Distingue cooperação, minimax robusto e conhecimento prévio do mecanismo, calcula extremos algébricos e atingimento por CAD, identifica regiões de políticas com garantias racionais ou algébricas e constrói perfis cardinais. Para custo médio esperado plenamente observável fornece limites sobre políticas de histórico arbitrário, com igualdade no controle sem feedback. A natureza não é reativa neste contrato; não se afirma síntese irrestrita geral em POMDPs. Consulte [fundamentação matemática](docs/OTIMIZACAO_ASSINTOTICA_POLITICAS_PARAMETROS.md) e [exemplos](examples/policy_parameter.json).

### Otimização de kernels racionais gerais

`mobs.rational_kernel` estende as entradas do kernel, da distribuição inicial e das recompensas a razões de polinômios. Preserva guardas dos denominadores antes dos cancelamentos simbólicos, rejeita ou exclui polos explicitamente, verifica a validade estocástica de todo o domínio e resolve ganhos assintóticos e expectativa descontada infinita por sistemas racionais e CAD própria. Admite síntese simultânea cooperativa, robusta e informada em domínios cartesianos definidos, e regiões de garantia racional. Consulte [fundamentação matemática](docs/OTIMIZACAO_KERNELS_RACIONAIS_GERAIS.md), [referência isolada](rational_kernel_reference.json) e [exemplos](examples/rational_kernel.json).

### Referência da versão 1.6.53

| Indicador | Resultado |
| --- | ---: |
| Trabalhos computacionais | 1.343 |
| Registros de certificação | 10.053 |
| Registros classificados como exatos | 9.694 |
| Testes aprovados acumulados | 2.203 |
| Novos testes executados na versão | 45 |
| Trabalhos herdados preservados | 1.313 |

Os 2.158 testes históricos foram executados na versão 1.6.52 e os 45 específicos foram executados na versão 1.6.53. A regressão integral não foi repetida na nova versão. A referência herdada e os relatórios de fonte e wheel da versão 1.6.52 foram preservados, com resultados idênticos verificados. Os 30 novos trabalhos foram reproduzidos por código-fonte e wheel 1.6.53 com relatórios idênticos; os 11 exemplos CLI passaram. A referência acumulada é uma montagem verificada dos relatórios de 1.6.52 e 1.6.53, rotulada em `verification.json`. Os novos trabalhos acrescentaram 37 registros, 33 exatos; os quatro registros restantes são controles de orçamento insuficiente. As contagens incluem subproblemas sintéticos e verificações auxiliares, não experimentos científicos independentes.

### Reproduzir e verificar

```bash
# Verificar a referência distribuída (requer SymPy e libz3 / extra algebraic)
python -m mobs.verify reference.json

# Executar toda a bateria de testes
python -m unittest discover -s tests -v

# Gerar e verificar uma nova referência
python -m mobs benchmark --out nova_referencia.json
python -S -m mobs.verify nova_referencia.json

# Conferir o manifesto da distribuição original
sha256sum -c SHA256SUMS
```

O manifesto verifica integridade dos arquivos, não autoria, correção universal do software ou adequação empírica do modelo. Se qualquer arquivo da distribuição for modificado, inclusive este README, seu hash correspondente deve ser atualizado para que o manifesto descreva a nova distribuição.

## Estrutura do projeto

```text
mobs/                   Biblioteca Python e verificadores
    core.py             Núcleo de otimização minimax
    engine.py           Composição de trabalhos
    common.py           Contratos básicos
    verify.py           Verificação de certificados
    protocol.py         Protocolo de serialização
    cli.py              Interface de linha de comando
    ...                 Extensões matemáticas e benchmarks
examples/               Entradas reproduzíveis
docs/                   Fundamentação, demonstrações e contratos
tests/                  Testes automatizados
reference.json          Referência computacional consolidada
verification.json       Relatório de certificação
tests.log               Registro da regressão
pyproject.toml          Metadados e dependências
```

## Documentação matemática

A documentação é organizada por problema matemático, e não por área de aplicação.

| Tema | Fundamentação e contratos |
| --- | --- |
| Núcleo e arquitetura | [Núcleo](docs/NUCLEO.md) · [Arquitetura](docs/ARQUITETURA.md) |
| Aquisição, geometria e capacidade | [Aquisição e robustez](docs/ITERACAO_1.md) · [Geometria vetorial](docs/ITERACAO_2.md) · [Otimização combinatória](docs/ITERACAO_3.md) · [Capacidade global](docs/ITERACAO_4.md) · [Topologia](docs/ITERACAO_5.md) |
| Processos adaptativos | [Aquisição adaptativa](docs/ITERACAO_6.md) · [Estado dinâmico](docs/ESTADO_DINAMICO.md) · [Custo esperado](docs/CUSTO_ESPERADO.md) · [Perfis adaptativos](docs/PERFIS_ADAPTATIVOS.md) · [Leis cardinais](docs/LEIS_CARDINAIS_ADAPTATIVAS.md) · [Perfis vetoriais](docs/PERFIS_ADAPTATIVOS_VETORIAIS.md) |
| Robustez | [Kernels condicionais](docs/KERNELS_CONDICIONAIS_INCERTOS.md) · [Ambiguidade não retangular](docs/AMBIGUIDADE_NAO_RETANGULAR.md) · [Wasserstein e KL](docs/WASSERSTEIN_KL.md) · [Leis robustas](docs/LEIS_CARDINAIS_ROBUSTAS.md) |
| Geometria e estrutura esparsa | [Perdas suaves](docs/PERDAS_VETORIAIS_SUAVES.md) · [Norma L2](docs/NORMA_L2_EXATA.md) · [Acoplamento de testemunhas](docs/ACOPLAMENTO_OTIMO_TESTEMUNHAS.md) · [Perfis subexponenciais](docs/PERFIS_SUBEXPONENCIAIS.md) · [Largura de árvore](docs/PERFIS_LARGURA_ARVORE.md) |
| Incerteza algébrica | [Ambiguidade multidimensional](docs/AMBIGUIDADE_MULTIDIMENSIONAL.md) · [Geometria algébrica](docs/GEOMETRIA_ALGEBRICA_INCERTEZA.md) |
| Regimes infinitos e assintóticos | [Horizonte infinito](docs/HORIZONTE_INFINITO.md) · [Horizonte infinito robusto](docs/HORIZONTE_INFINITO_ROBUSTO.md) · [Leis cardinais assintóticas](docs/LEIS_CARDINAIS_ASSINTOTICAS.md) |
| Aprendizagem e exploração | [Aprendizagem de kernels](docs/APRENDIZAGEM_KERNELS.md) · [Aprendizagem ativa](docs/APRENDIZAGEM_ATIVA_ESTADOS_OCULTOS.md) · [Exploração contínua ótima](docs/EXPLORACAO_CONTINUA_OTIMA.md) · [Estimação de POMDPs](docs/ESTIMACAO_POMDP_IRRESTRITA.md) |
| Transformações temporais | [Aprendizagem não estacionária](docs/APRENDIZAGEM_NAO_ESTACIONARIA.md) · [Detecção de mudanças](docs/DETECCAO_OTIMA_MUDANCAS.md) · [Estimação temporal de POMDPs](docs/ESTIMACAO_POMDP_NAO_ESTACIONARIA.md) |
| Síntese de controladores | [Síntese em horizonte ilimitado](docs/SINTESE_CONTROLADORES_HORIZONTE_ILIMITADO.md) |
| Otimização contínua | [Acoplamentos estruturais multi-mundo](docs/ACOPLAMENTOS_ESTRUTURAIS_MULTI_MUNDO.md) · [Otimização global contínua sem desconto](docs/OTIMIZACAO_GLOBAL_CONTINUA_SEM_DESCONTO.md) |
| CVaR conjunto ilimitado | [CVaR minimax de trajetórias conjuntas](docs/CVAR_MINIMAX_TRAJETORIAS_CONJUNTAS.md) |
| Fatorações causais dinâmicas | [Fatorações causais dinâmicas gerais](docs/FATORACOES_CAUSAIS_DINAMICAS_GERAIS.md) |
| Decisão e regret | [Minimização ótima de regret](docs/MINIMIZACAO_OTIMA_REGRET.md) · [Adversários endógenos](docs/ADVERSARIOS_ENDOGENOS.md) · [Regret de alta probabilidade](docs/REGRET_ALTA_PROBABILIDADE.md) · [Otimização geral de CVaR](docs/OTIMIZACAO_GERAL_CVAR.md) · [Regret probabilístico endógeno](docs/REGRET_PROBABILISTICO_ENDOGENO.md) · [Acoplamentos contrafactuais](docs/ACOPLAMENTOS_CONTRAFACTUAIS.md) · [Regret sem desconto](docs/REGRET_SEM_DESCONTO.md) · [CVaR dinâmico aninhado](docs/CVAR_DINAMICO_ANINHADO.md) · [Comparadores aleatórios](docs/COMPARADORES_ALEATORIOS_HORIZONTE_ILIMITADO.md) · [Comparadores endógenos infinitos](docs/COMPARADORES_ENDOGENOS_HORIZONTE_INFINITO.md) |

## Escopo científico e limitações

MOBS é software de pesquisa, não uma solução universal para aprendizagem ou tomada de decisão. Toda garantia é condicional ao modelo, à perda, aos recursos, à classe de políticas e à incerteza especificados.

- Perfis completos e árvores de políticas podem crescer exponencialmente. Algoritmos esparsos e parametrizados dependem de propriedades estruturais específicas; não eliminam a complexidade geral.
- A reconstrução racional e a busca por certificados algébricos podem não fechar o intervalo. A busca de Gram não constitui uma hierarquia SOS completa.
- Estimação irrestrita significa kernels livres **dentro de dimensões finitas delimitadas**, não identificação universal de estados ocultos ou de qualquer processo estocástico. Equivalência observacional e deriva irrestrita podem tornar a recuperação impossível.
- Garantias estatísticas exigem hipóteses explícitas de coleta, previsibilidade, independência, permutabilidade ou deriva, conforme o módulo. Ausência de alarme não demonstra ausência de mudança.
- Ambiguidade persistente, retangular e causal são classes diferentes. Custo médio pontual, custo médio uniforme e limite descontado normalizado não são automaticamente equivalentes.
- Regret esperado não implica regret sublinear de alta probabilidade. Um comparador independente não equivale a um comparador contrafactual que compartilha a mesma aleatoriedade.
- O acoplamento causal por pares é bilateral em relação aos históricos físicos completos e permite escolha do transporte condicional ao plano. O módulo multi-mundo implementa uma lei estrutural comum finita; fatorações latentes finitas e dependência temporal estão implementadas nos contratos documentados; síntese dinâmica irrestrita, cardinalidades latentes desconhecidas e SCMs infinitos exigem restrições adicionais.
- A enumeração de regras causais é limitada; o relatório distingue cobertura completa de cota superior relaxada. O comparador conhece a regra fixada, não a semente do decisor.
- CVaR estático é de pré-compromisso. O CVaR aninhado está implementado nas classes documentadas; consistência de reotimização de jogos com modelos persistentes, síntese irrestrita de POMDPs infinitos e restrições explícitas de CVaR com outros objetivos estão fora do contrato atual.
- Os benchmarks não constituem validação empírica externa. A revisão científica independente, a investigação de prioridade bibliográfica e a formalização em Lean permanecem pendentes.

## Direções de pesquisa

A continuidade do projeto inclui CVaR aninhado em POMDPs infinitos e restrições de risco com objetivos distintos, adversários endógenos contínuos, otimização irrestrita de leis multi-mundo com dependência temporal e acoplamentos contrafactuais contínuos, síntese ótima de políticas para garantias probabilísticas ilimitadas em POMDPs gerais, aprendizagem sobre classes irrestritas de processos, redução de complexidade e formalização dos certificados. São direções em aberto, não funcionalidades prometidas como concluídas.

## Licença e citação

A distribuição 1.6.53 não contém licença aberta explícita. A publicação do código não equivale automaticamente à concessão de direitos de uso, modificação ou redistribuição; consulte o titular dos direitos para essas permissões.

Para citar o projeto, identifique **MOBS — Minimax Obstruction Benchmark Suite**, a versão utilizada, o endereço permanente do repositório ou da release e a documentação matemática correspondente. A distribuição não declara DOI ou referência bibliográfica oficial. Ao reutilizar resultados, explicite também o contrato matemático, a entrada e o certificado utilizados.

---

**MOBS — investigação matemática dos limites da informação recuperável.**


## Comparadores com memória ilimitada

O módulo introduzido no Core 1.6.38 certifica o oráculo de histórico irrestrito em POMDPs finitos: limites descontados de largura no máximo $\beta^H$, relaxação plenamente observável e caudas admissíveis para custo médio, solução exata para tipos ocultos estáticos passivos e regret minimax relativo a esse oráculo. A família binária ruidosa tem ótimo médio zero com histórico ilimitado, mas nenhum controlador finito homogêneo atinge zero. A comparação probabilística com o oráculo aleatório passivo admite transportes iniciais, quantis e CVaR. Não se afirma decidibilidade para a síntese irrestrita geral sem desconto.

```python
from mobs.unlimited_comparator import unlimited_binary_memory
from mobs.verify import verify_job
r = verify_job(unlimited_binary_memory(memory_radius=1))
print(r["bounds"])  # [0, 0], ótimo médio irrestrito
print(r["finite_memory_witness"])  # 5/26, testemunho finito
```

- [Fundamentação e contratos](docs/COMPARADORES_MEMORIA_ILIMITADA.md)
- [Exemplos CLI](examples/unlimited_comparator.json)
- [Testes específicos](tests/test_unlimited_comparator.py)

35 trabalhos adicionais, 96 registros (80 exatos), 59 testes específicos. Os 873 trabalhos anteriores e seus relatórios foram preservados; os 1421 testes herdados e os 59 novos passaram em execuções complementares.

## Core 1.6.54 — CAD parcial

Nova rota opt-in `partial_cad_eliminate`, `partial_cad_optimize`, `partial_cad_quantified_optimum`, `partial_cad_profile`. Projeção conservadora, poda booleana e quantificada, amostras sob demanda, heurística dentro de blocos. [Fundamentação](docs/CAD_PARCIAL_ALTA_EFICIENCIA.md). 18 comparações: 3357 para 456 células, resultados iguais. 30 novos trabalhos, 36 registros (35 exatos), 38 testes novos. Totais acumulados: 1373 trabalhos, 10089 registros, 9729 exatos, 2241 testes aprovados historicamente. A regressão histórica não foi repetida; fonte e wheel reproduziram os 30 novos trabalhos. `partial_cad_reference.json` é a referência isolada e `partial_cad_validation.json` contém as comparações.
