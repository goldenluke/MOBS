# MOBS — Minimax Obstruction Benchmark Suite

O MOBS é uma biblioteca de pesquisa matemática baseada na **Teoria Matemática dos Perfis de Obstrução Minimax (POM)**. Seu propósito é investigar o que pode ser recuperado, representado ou decidido quando diferentes funções, cenários ou mecanismos precisam compartilhar recursos informacionais e regras de decisão.

A questão central não é apenas quanto um algoritmo consegue recuperar, mas **qual é o melhor desempenho que qualquer estratégia admissível pode garantir sob um contrato matemático explícito**. O projeto distingue limitações do algoritmo, da representação, da informação disponível e da estrutura do próprio problema.

O Core é independente de domínio. Reúne modelos abstratos, solucionadores, verificadores de certificados, contraexemplos e benchmarks sintéticos. Não constitui um produto aplicado validado nem uma biblioteca de propósito geral para todos os problemas de otimização.

[Fundamentação](#fundamentação-matemática) · [Capacidades](#capacidades-do-core) · [CAD e aprendizagem](#cad-adaptativa-e-aprendizagem-de-desempenho) · [Instalação](#instalação) · [Exemplos](#exemplos-reproduzíveis) · [Validação](#validação-e-reprodutibilidade) · [Documentação](#documentação) · [Limitações](#escopo-e-limitações)

## O problema científico

Uma representação pode ser suficiente para recuperar cada informação isoladamente e, ainda assim, ser inadequada quando várias informações precisam ser recuperadas por uma regra compartilhada. Uma política pode funcionar em cada mecanismo conhecido e falhar quando precisa agir sem identificar qual mecanismo está em vigor. Uma sequência de decisões pode ser localmente viável e globalmente incompatível.

O MOBS investiga essas situações por meio de problemas de otimização e certificados que procuram responder a perguntas como:

- Qual é o menor risco simultaneamente garantível em uma família de cenários?
- Qual é a menor subfamília capaz de testemunhar a dificuldade global?
- Quanto da obstrução coletiva é invisível à análise de pares?
- Quanto se perde ao compartilhar uma representação, um decodificador, uma política ou um orçamento de observações?
- Uma garantia é impossível ou apenas não foi encontrada pelo solucionador?
- Como esses limites se alteram sob incerteza amostral, causalidade, adaptação temporal e memória?

## Fundamentação matemática

### Perfis de obstrução minimax

Seja $K$ um kernel estocástico finito. Para cada cenário $i$, sejam $g_i$ um alvo escalar e $s_i>0$ uma escala de normalização. Uma regra de recuperação compartilhada $a$ induz a perda

$$
L_i(a)=\frac{1}{s_i}\sum_v K_{iv}|a_v-g_i|.
$$

Para cada subfamília não vazia $J$, define-se

$$
\mathcal S_J(K)=\inf_a\max_{i\in J}L_i(a).
$$

O perfil cardinal de obstrução organiza os riscos de acordo com a cardinalidade das subfamílias:

$$
\mathfrak O_k(K)=\max_{1\leq |J|\leq k}\mathcal S_J(K),\qquad k=1,\ldots,n.
$$

Por inclusão das famílias admissíveis, $\mathfrak O_1\leq\cdots\leq\mathfrak O_n$. O risco global é $\mathfrak O_n$. A menor cardinalidade que o testemunha é

$$
\kappa=\min\{k:\mathfrak O_k=\mathfrak O_n\}.
$$

Para $n\geq2$, o excesso coletivo é

$$
\Delta_{\mathrm{col}}=\mathfrak O_n-\mathfrak O_2.
$$

Quando $\Delta_{\mathrm{col}}>0$, o pior problema pareado não reproduz integralmente a obstrução global. Essa conclusão é relativa ao modelo, à perda e à classe de estratégias especificados.

No contrato estático escalar sob perda absoluta, uma das leis cardinais estudadas é

$$
\mathfrak O_k\geq\frac{k-1}{\ell-1}\mathfrak O_\ell,
\qquad 2\leq k\leq\ell\leq n.
$$

As extensões vetoriais, robustas, topológicas e dinâmicas têm hipóteses próprias. Não se deve transferir automaticamente essa lei a qualquer jogo ou problema estocástico.

### Da recuperação estática à decisão robusta

Para uma classe de políticas $\Pi$, uma família de mecanismos $\Theta$ e uma perda funcional $R$, a formulação robusta assume a forma

$$
V_{\mathrm{rob}}=\inf_{\pi\in\Pi}\sup_{\theta\in\Theta}R(\pi,\theta).
$$

Quando o mecanismo pode ser conhecido antes da escolha da política, a ordem de otimização muda. Com as mesmas classes admissíveis,

$$
\inf_\pi\inf_\theta R(\pi,\theta)
\leq \sup_\theta\inf_\pi R(\pi,\theta)
\leq \inf_\pi\sup_\theta R(\pi,\theta).
$$

O intervalo entre o valor informado e o robusto expressa o custo de decidir sem conhecer previamente o mecanismo, dentro do contrato adotado.

O Core também distingue perda esperada, regret, risco de cauda, custo médio assintótico e garantias probabilísticas. Por exemplo, para uma perda aleatória integrável $Z$ e massa de cauda superior $\alpha\in(0,1]$,

$$
\operatorname{CVaR}_\alpha(Z)=\inf_{\eta\in\mathbb R}
\left\{\eta+\frac{\mathbb E[(Z-\eta)_+]}{\alpha}\right\}.
$$

Esses funcionais não são intercambiáveis. A classe de políticas, a informação observável, a ordem das escolhas e a temporalidade do risco integram o contrato matemático de cada problema.

### Certificação semialgébrica

Uma garantia robusta pode ser escrita, por exemplo, como

$$
\exists w\in\mathcal P\;\forall\theta\in\Theta:\ J(w,\theta)\leq z.
$$

Quando os domínios e o desempenho possuem representações semialgébricas adequadas, a eliminação de quantificadores permite descrever os limiares admissíveis, identificar extremos algébricos e distinguir valores atingidos de ínfimos ou supremos não atingidos.

Para a refutação de sistemas polinomiais, uma identidade verificável da forma

$$
-1=\sum_I\sigma_I(x)\prod_{i\in I}g_i(x)+\sum_jq_j(x)h_j(x)
$$

com $\sigma_I$ somas de quadrados certifica a inviabilidade de $g_i(x)\geq0$, $h_j(x)=0$: em qualquer ponto admissível, o lado direito seria não negativo. O Core contém uma rota de verificação racional dessas identidades que não depende de Z3, NumPy, SciPy ou SymPy.

## Capacidades do Core

| Eixo | Capacidades implementadas nos contratos suportados |
| --- | --- |
| Perfis minimax | Risco global, perfil cardinal, ordem crítica, excesso coletivo, testemunhas e limites certificados |
| Geometria e representação | Perdas escalares e vetoriais, capacidade de codificadores compartilhados, múltiplos alvos, normas e compatibilidade |
| Otimização combinatória | Seleção de observações, custos heterogêneos, restrições de recursos e decomposições estruturais |
| Topologia | Nervos de compatibilidade, filtrações e homologia persistente |
| Aquisição adaptativa | Políticas sequenciais, observações condicionais, estados ocultos, custos e informação parcial |
| Estatística e aprendizagem | Incerteza amostral, aprendizagem de kernels, exploração ativa e estimação de mecanismos |
| Robustez distribucional | Ambiguidade persistente, retangular e não retangular; variação total, Wasserstein-1 e KL |
| Regret e risco | Regret esperado, probabilístico e contrafactual; CVaR estático, conjunto e aninhado; limites de alta probabilidade |
| Causalidade | Acoplamentos contrafactuais, mundos estruturais compartilhados, independências latentes e fatorações dinâmicas |
| Horizonte infinito | Desconto, custo médio, classes recorrentes, controladores de estados finitos e cotas para estratégias gerais em contratos específicos |
| Síntese paramétrica | Otimização simultânea de políticas e parâmetros; valores cooperativos, informados e robustos |
| Kernels não lineares | Famílias polinomiais e racionais, mudanças de suporte, singularidades, polos e extremos não atingidos |
| Geometria algébrica real | Decisão semialgébrica, isolamento de raízes, identificação automática de ótimos algébricos e eliminação de quantificadores |
| Inviabilidade | Certificados lineares e polinomiais, matrizes de Gram verificadas racionalmente e refutação de violações de limites |
| Seleção de solucionadores | Portfólio CAD adaptativo, aprendizagem empírica de desempenho, atualização de modelos e fallback certificado |

A modularidade não implica que toda combinação dessas capacidades esteja implementada. Consulte os contratos e os limites de cada extensão.

## CAD adaptativa e aprendizagem de desempenho

A decomposição algébrica cilíndrica (CAD) constitui uma das rotas de decisão do Core. A arquitetura foi ampliada em etapas:

| Rota ou extensão | Versão | Estratégia |
| --- | --- | --- |
| Integral | 1.6.49 | Projeção conservadora e levantamento completo |
| Parcial | 1.6.54 | Poda lógica, levantamento seletivo e encerramento antecipado de quantificadores |
| Equacional | 1.6.56 | Projeção reduzida orientada por equações obrigatórias, com tratamento conservador de degenerescências |
| Local | 1.6.57 | Decomposição lógica, guardas, especialização racional de fibras e reutilização de projeções |
| Adaptativa | 1.6.58 | Escolha estrutural da rota, feedback de interrupções e escalonamento de limites |
| Aprendida | 1.6.59 | Estimativa empírica de custo e probabilidade de conclusão, com abstenção e fallback |

```mermaid
flowchart TD
    F[Problema semialgébrico] --> S[Características estruturais]
    H[Histórico de execução] --> M[Modelo de desempenho]
    S --> P[Seletor de rotas]
    M --> P
    P --> A[CAD integral]
    P --> B[CAD parcial]
    P --> C[CAD equacional]
    P --> D[CAD local]
    A --> V[Verificação da rota]
    B --> V
    C --> V
    D --> V
    V -->|Conclusivo| R[Resultado certificado]
    V -->|Inconclusivo| T[Nova tentativa ou unknown]
```

O seletor aprendido utiliza 15 características estruturais e vizinhança ponderada. Para uma rota $a$, estima a perda operacional $C_a+P(1-S_a)$, em que $C_a$ é o custo observado, $S_a$ indica conclusão e $P$ penaliza tentativas inconclusivas. A previsão é regularizada e utiliza somente observações compatíveis com a tarefa, a configuração e os limites da tentativa. Sem suporte suficiente para as rotas permitidas, o seletor retorna à heurística estrutural.

**O modelo orienta a busca, não demonstra a conclusão.** Cada resultado conclusivo continua sujeito à verificação algébrica da rota correspondente. O modelo utilizado é vinculado ao certificado, permitindo reproduzir a decisão de seleção mesmo após atualizações do histórico.

### Evidências de desempenho

| Experimento | Resultado observado |
| --- | --- |
| CAD parcial versus integral (18 controles) | 3.357 → 456 células; redução de 86,42%; concordância 18/18 |
| CAD equacional versus parcial (22 comparações concluídas) | 736 → 240 células; redução de 67,39% |
| CAD local versus equacional (26 comparações concluídas) | 397 → 500 células; aumento de 25,94% |
| Seleção adaptativa (24 controles) | 24/24 conclusivos; 83 concordâncias em 96 comparações, 13 inconclusivas |

As reduções não são cumulativas, pois as baterias são diferentes. A localização pode ser vantajosa em problemas separáveis e mais cara em problemas acoplados.

**Aprendizagem de desempenho — 1.6.59.** O modelo congelado contém 96 observações de 24 instâncias históricas; 32 observações de oito novos controles ficaram fora do treinamento. Na validação retrospectiva, os grupos de problemas avaliados foram excluídos do treino.

| Métrica | Heurística | Seleção aprendida |
| --- | ---: | ---: |
| Primeiras tentativas conclusivas (validação agrupada) | 23/24 | 24/24 |
| Perda penalizada média da primeira tentativa | 150,604 ms | 70,929 ms |
| Custo médio simulado do portfólio | 68,029 ms | 70,929 ms |
| Primeiras tentativas conclusivas (oito novos controles) | 8/8 | 8/8 |
| Custo médio nos oito novos controles | 11,544 ms | 12,061 ms |

A perda penalizada retrospectiva diminuiu, mas o custo médio simulado do portfólio aumentou 4,26% e o custo médio nos oito novos controles aumentou 4,48%. Não há evidência de aceleração geral. O corpus é pequeno, sintético e baseado em medições isoladas; os custos do portfólio são simulados a partir dessas medições. Os limites estruturais não são timeouts e a penalização não corresponde ao PAR10 clássico.

Dados: [modelo congelado](learned_cad_model.json) · [telemetria](learned_cad_telemetry.json) · [validação](learned_cad_validation.json) · [metodologia](docs/APRENDIZAGEM_DESEMPENHO_SOLUCIONADORES.md).

## Instalação

Requer Python 3.11 ou superior, em uma plataforma compatível com as dependências declaradas em [`pyproject.toml`](pyproject.toml).

```bash
git clone https://github.com/goldenluke/MOBS.git
cd MOBS
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[cad,projection,algebraic]'
python -m mobs --help
```

No Windows, ative o ambiente com `.venv\Scripts\Activate.ps1` no PowerShell. Se estiver utilizando a distribuição ZIP, basta extraí-la e executar os comandos na sua raiz, sem clonar novamente.

O pacote básico (`python -m pip install .`) declara NumPy 2.3.5 e SciPy 1.17.0. Os extras `cad` e `projection` acrescentam SymPy; o extra `algebraic` instala Z3 para os contratos históricos que o utilizam. A CAD própria não executa Z3, mas utiliza SymPy em operações algébricas elementares.

A distribuição 1.6.59 inclui o wheel instalável:

```bash
python -m pip install 'dist/mobs_minimax-1.6.59-py3-none-any.whl[cad,projection,algebraic]'
```

## Exemplos reproduzíveis

### 1. Obstrução coletiva invisível à análise de pares

Três cenários compartilham dois resultados observáveis. A tolerância desejada é $2/5$.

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

Saída:

```text
[('0', '0'), ('1/3', '1/3'), ('1/2', '1/2')]
3 certified
```

Cada par possui risco de no máximo $1/3$, inferior à tolerância. A família completa possui risco $1/2$ e excesso coletivo $1/6$. O certificado distingue a compatibilidade pareada da incompatibilidade global nesse limiar.

### 2. Identificação automática de um ótimo irracional

O controle de independência latente minimiza

$$
\max\left(\left|p-\frac12\right|,\left|q-\frac12\right|,pq\right),\qquad (p,q)\in[0,1]^2.
$$

```python
from mobs.partial_cad import partial_cad_optimize
from mobs.exact_real_benchmark import audit_problem
from mobs.verify import verify_job

domain, objective = audit_problem()
job = partial_cad_optimize(3, domain, objective, strategy="zero_first")
r = verify_job(job)

print(r["value"])
print(r["attainment"])
print(r["elimination"]["cells_per_level"])
```

Saída:

```text
{'polynomial': [1, -8, 4], 'root': 1}
attained
[19, 43, 55]
```

O polinômio é $4t^2-8t+1$ e sua primeira raiz real representa exatamente $1-\sqrt3/2$. O valor não é fornecido como candidato. A CAD parcial constrói 117 células nesse controle.

### 3. Eliminação de quantificadores com seleção aprendida

A fórmula $\exists y:y^2=x$ é equivalente a $x\geq0$. Execute o exemplo a partir da raiz da distribuição para utilizar o modelo congelado.

```python
import json
from pathlib import Path
from mobs.exact_real_contract import var, atom, plus, scale, times
from mobs.learned_cad import learned_cad_eliminate
from mobs.verify import verify_job

x, y = var(2, 0), var(2, 1)
f = atom(plus(times(y, y), scale(x, -1)))
model = json.loads(Path("learned_cad_model.json").read_text())

job = learned_cad_eliminate(
    dimension=2,
    formula=f,
    free_variables=[0],
    performance_model=model,
    budget_divisors=[1],
    limits={"max_cells": 300, "max_projection": 80, "max_work": 100000},
)
r = verify_job(job)

print(r["status"], r["selected_route"])
print(r["rankings"][0]["learned"])
print(r["formula"])
```

Com o modelo distribuído, as duas primeiras linhas são:

```text
eliminated local
True
```

A última linha contém a representação polinomial sem quantificadores da resposta. A rota selecionada depende do modelo e da configuração; a equivalência matemática não deve depender dessa escolha. Sem um modelo explícito, a interface utiliza a heurística.

### 4. Interface de linha de comando

```bash
python -m mobs run examples/jobs.json --out resultado.json
python -m mobs.verify resultado.json

python -m mobs run examples/learned_cad.json --out resultado_cad.json
python -m mobs.verify resultado_cad.json
```

Veja [examples/](examples/) para os demais contratos. Os arquivos JSON permitem conservar a entrada, o resultado e o certificado para verificação posterior.

## Certificação: o que significa um resultado?

| Resultado | Interpretação |
| --- | --- |
| Exato | Valor, decisão ou propriedade fechada no contrato utilizado |
| Intervalar | Limites inferior e superior verificados; não implica igualdade |
| Inviabilidade | Ausência de solução no domínio explicitamente especificado |
| Não atingido | Ínfimo ou supremo certificado sem parâmetro admissível que o realize |
| Inconclusivo (`unknown`) | A rota não encerrou a certificação sob os limites disponíveis |

A base de confiança depende do módulo. Há provas portáteis verificadas por aritmética racional, testemunhas e limites primais/duais, e certificados cuja verificação recompõe algoritmos algébricos usando SymPy ou solucionadores históricos. Não se trata de uma formalização integral em um assistente de provas. Uma execução inconclusiva não demonstra inviabilidade nem factibilidade.

## Validação e reprodutibilidade

### Referência consolidada — Core 1.6.59

| Indicador | Quantidade |
| --- | ---: |
| Trabalhos da referência | 1.536 |
| Tipos de contratos | 264 |
| Registros de certificação | 10.276 |
| Registros classificados como exatos | 9.906 |
| Testes distintos aprovados acumulados | 2.472 |
| Novos testes da 1.6.59 | 43/43 |
| Regressão dos módulos CAD herdados | 235/235 |
| Novos trabalhos da extensão | 34 |
| Novos registros exatos | 38/40 |
| Módulos Python do wheel | 243 |

Os 1.502 trabalhos herdados foram preservados. Os relatórios integrais do código-fonte e do wheel da 1.6.59 são idênticos byte a byte. A regressão histórica completa não foi repetida nessa versão: o total de 2.472 testes é acumulado, não uma única execução integral da 1.6.59. A última consolidação integral de toda a bateria ocorreu na 1.6.56, conforme o histórico de releases; consulte os logs de cada versão.

As contagens representam contratos, subproblemas sintéticos e verificações auxiliares. Não equivalem a milhares de experimentos científicos independentes nem demonstram ausência de erros.

### Reproduzir as verificações

```bash
# Referência matemática integral
python -m mobs.verify reference.json

# Bateria completa de testes
python -m unittest discover -s tests -v

# Testes da nova extensão
python -m unittest discover -s tests -p test_learned_cad.py -v

# Certificados portáteis sem bibliotecas externas
python -S -m mobs.verify infeasibility_portable.json

# Experimento de seleção aprendida (novas medições de tempo podem variar)
python learned_cad_experiment.py
```

### Auditar a distribuição original

Use uma extração limpa do ZIP, com dependências instaladas em um ambiente externo. O manifesto descreve a distribuição original; criar arquivos dentro dela, alterar o README ou clonar uma versão diferente pode invalidar a auditoria estrita.

```bash
python -B -m mobs.release_audit "$PWD"
sha256sum -c SHA256SUMS

# Reproduzir testes, referência fonte/wheel e exemplos em diretório externo
python release/reproduce.py --out ../mobs-repro-1.6.59
```

A auditoria estática verifica a consistência dos relatórios armazenados e a integridade dos arquivos, mas não reexecuta os certificados. SHA-256 sem assinatura ou digest confiável não autentica autoria. A distribuição original contém 1.116 registros no manifesto.

**Evidências:** [referência matemática](reference.json) · [relatório fonte](verification.json) · [relatório wheel](wheel_verification.json) · [logs de testes](tests.log) · [relatório de release](release_validation_1.6.59.json) · [manifesto](SHA256SUMS).

## Estrutura do repositório

```text
MOBS/
├── mobs/                     # Núcleo, solucionadores, contratos e verificadores
│   ├── core.py               # Otimização minimax
│   ├── engine.py             # Construção de trabalhos
│   ├── verify.py             # Verificação de certificados
│   ├── protocol.py           # Protocolo e serialização
│   ├── cli.py                # Interface de linha de comando
│   ├── cad.py                # CAD integral
│   ├── partial_cad.py         # CAD parcial
│   ├── equational_cad.py      # Projeção reduzida
│   ├── local_cad.py           # Projeção localizada
│   ├── adaptive_cad.py        # Seletor estrutural
│   ├── learned_cad.py         # Seletor aprendido
│   └── ...
├── docs/                     # Teoremas, demonstrações e contratos
├── examples/                 # Exemplos executáveis
├── tests/                    # Testes automatizados
├── release/                  # Auditoria e reprodução
├── reference.json            # Referência matemática acumulada
├── learned_cad_model.json    # Modelo de desempenho congelado
├── pyproject.toml            # Dependências e configuração
└── SHA256SUMS                # Manifesto da distribuição original
```

## Documentação

| Área | Leituras selecionadas |
| --- | --- |
| Fundamentos | [Núcleo](docs/NUCLEO.md) · [Arquitetura](docs/ARQUITETURA.md) · [Manuscrito POM](https://github.com/goldenluke/POM) |
| Representações e topologia | [Perdas vetoriais](docs/ITERACAO_2.md) · [Capacidade global](docs/ITERACAO_4.md) · [Topologia](docs/ITERACAO_5.md) |
| Aquisição e robustez | [Aquisição adaptativa](docs/ITERACAO_6.md) · [Leis cardinais adaptativas](docs/LEIS_CARDINAIS_ADAPTATIVAS.md) · [Ambiguidade não retangular](docs/AMBIGUIDADE_NAO_RETANGULAR.md) |
| Aprendizagem de mecanismos | [Aprendizagem de kernels](docs/APRENDIZAGEM_KERNELS.md) · [Exploração contínua](docs/EXPLORACAO_CONTINUA_OTIMA.md) · [Estimação de POMDPs](docs/ESTIMACAO_POMDP_IRRESTRITA.md) |
| Regret e risco | [Regret endógeno](docs/REGRET_PROBABILISTICO_ENDOGENO.md) · [Regret sem desconto](docs/REGRET_SEM_DESCONTO.md) · [CVaR aninhado](docs/CVAR_DINAMICO_ANINHADO.md) · [CVaR de trajetórias](docs/CVAR_MINIMAX_TRAJETORIAS_CONJUNTAS.md) |
| Causalidade | [Acoplamentos](docs/ACOPLAMENTOS_CONTRAFACTUAIS.md) · [Fatorações latentes](docs/FATORACOES_CAUSAIS_INDEPENDENCIAS_LATENTES.md) · [Fatorações dinâmicas](docs/FATORACOES_CAUSAIS_DINAMICAS_GERAIS.md) |
| Decisão algébrica | [Decisão exata](docs/DECISAO_ALGEBRICA_EXATA_MULTIDIMENSIONAL.md) · [Ótimos algébricos](docs/IDENTIFICACAO_AUTOMATICA_OTIMOS_ALGEBRICOS.md) · [CAD integral](docs/ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md) |
| Certificados portáteis | [Inviabilidade independente do Z3](docs/CERTIFICADOS_INVIABILIDADE_INDEPENDENTES_Z3.md) |
| Otimização assintótica | [Kernels polinomiais](docs/OTIMIZACAO_ASSINTOTICA_KERNELS_POLINOMIAIS.md) · [Políticas e parâmetros](docs/OTIMIZACAO_ASSINTOTICA_POLITICAS_PARAMETROS.md) · [Kernels racionais](docs/OTIMIZACAO_KERNELS_RACIONAIS_GERAIS.md) |
| CAD eficiente | [Parcial](docs/CAD_PARCIAL_ALTA_EFICIENCIA.md) · [Equacional](docs/PROJECAO_REDUZIDA_RESTRICOES_EQUACIONAIS.md) · [Local](docs/CAD_LOCAL_PROJECAO_SOB_DEMANDA.md) |
| Seleção de solucionadores | [Adaptativa](docs/SELECAO_ADAPTATIVA_CERTIFICADA_CAD.md) · [Aprendizagem de desempenho](docs/APRENDIZAGEM_DESEMPENHO_SOLUCIONADORES.md) |
| Reprodutibilidade | [Consolidação e regressão](docs/CONSOLIDACAO_REGRESSAO_INTEGRAL.md) |

Consulte [docs/](docs/) para a documentação completa, incluindo referências bibliográficas das técnicas clássicas incorporadas ao projeto.

## Possíveis aplicações

A formulação abstrata permite investigar auditoria de embeddings e representações de IA, compressão orientada a múltiplos alvos, seleção de sensores, comunicação sob orçamento informacional, robótica, estatística e planejamento de observações. Em cada aplicação, é necessário definir um contrato apropriado, estimar a incerteza dos mecanismos e demonstrar utilidade incremental frente a métodos existentes.

Essas são direções de pesquisa, não aplicações validadas pela referência sintética do Core.

## Escopo e limitações

- As garantias são condicionadas ao modelo, ao domínio, à perda, às observações e à classe de estratégias explicitamente especificados.
- A complexidade da enumeração combinatória e da CAD pode ser elevada. Poda, projeção reduzida e aprendizagem não eliminam o pior caso duplamente exponencial da CAD.
- Síntese exata de famílias finitas ou paramétricas não equivale a resolver irrestritamente POMDPs, jogos infinitos ou mecanismos causais gerais. A rota local implementada não é uma implementação integral do LPCAD clássico.
- A seleção aprendida não garante a rota mais rápida, depende da cobertura do histórico e ainda não possui validação ampla em corpora externos. As cotas de recursos são por tentativa/subproblema, não um orçamento global estrito de tempo ou memória.
- A formalização integral dos certificados em Lean, a revisão científica externa, a investigação de prioridade bibliográfica e a reprodução independente por terceiros permanecem em aberto.

### Próximas direções

| Frente | Estado |
| --- | --- |
| Ampliação de corpus e avaliação externa de desempenho | Pendente |
| Aprendizagem contextual e modelos para tempos censurados | Pendente |
| Orçamento global compartilhado e portfólio paralelo | Pendente |
| Cylindrical Algebraic Covering incremental | Pendente |
| Propagação certificada por intervalos e projeção local pontual | Pendente |
| Formalização em assistente de provas | Pendente |

## Autoria e citação

**Lucas Amaral Dourado** — desenvolvimento da Teoria Matemática dos Perfis de Obstrução Minimax e do MOBS.

Ao citar o software, registre a versão, o repositório e o contrato ou certificado utilizado. Sugestão de referência, sem DOI declarado na distribuição:

```text
DOURADO, Lucas Amaral. MOBS — Minimax Obstruction Benchmark Suite.
Core 1.6.59. Software de pesquisa matemática, 2026.
https://github.com/goldenluke/MOBS
```

O projeto utiliza resultados e técnicas da literatura matemática existente, como minimax, programação linear, CVaR, Positivstellensatz e CAD. A incorporação dessas técnicas não constitui reivindicação de autoria sobre elas.

## Licença

MIT.
