# MOBS — Minimax Obstruction Benchmark Suite

**Biblioteca de pesquisa matemática para a identificação, otimização e certificação de obstruções à recuperação de informação e à decisão sob incerteza.**

O **MOBS** é uma biblioteca computacional fundamentada na **Teoria Matemática dos Perfis de Obstrução Minimax**, que investiga os limites da informação recuperável quando diferentes cenários, funções, restrições ou contextos precisam compartilhar uma mesma regra de decisão.

Em vez de avaliar somente o desempenho de um algoritmo específico, o projeto procura caracterizar o melhor desempenho garantível sobre uma classe de estratégias matematicamente definida. Seu núcleo reúne teoria minimax, otimização convexa e não convexa, geometria algébrica real, processos estocásticos, inferência causal, aprendizagem sequencial e métodos de certificação computacional.

O núcleo é independente de domínio. Os benchmarks distribuídos são abstratos e sintéticos, concebidos para investigar propriedades matemáticas, testar algoritmos e reproduzir certificados.

[Fundamentação](#fundamentação-matemática) · [Funcionalidades](#funcionalidades) · [Instalação](#instalação) · [Exemplos](#exemplos) · [Certificação](#certificação-e-reprodutibilidade) · [Documentação](#documentação) · [Limitações](#escopo-e-limitações)

## Por que MOBS?

Um sistema pode apresentar baixo desempenho porque o algoritmo utilizado é inadequado ou porque a informação disponível não permite atingir a precisão desejada. Essas duas situações exigem soluções diferentes. No segundo caso, substituir o algoritmo pode não eliminar a dificuldade.

O MOBS permite formular e investigar perguntas como:

- Qual é o menor erro que pode ser garantido simultaneamente em uma família de cenários?
- Uma representação que preserva informações para cada tarefa isoladamente também permite recuperá-las em conjunto?
- Quanto da dificuldade coletiva permanece invisível em comparações pareadas?
- Qual é o custo informacional de decidir sem conhecer o mecanismo que produz os dados?
- Como os limites se modificam quando as observações são adquiridas adaptativamente, os mecanismos mudam no tempo ou as trajetórias possuem dependência causal?
- É possível demonstrar que determinada garantia é matematicamente inviável, independentemente do algoritmo utilizado?

## Fundamentação matemática

### Perfis de obstrução minimax

Seja $K$ um kernel estocástico finito. Para cada cenário $i$, considere um alvo escalar $g_i$, uma escala positiva $s_i$ e uma regra de recuperação compartilhada $a$. Sob perda absoluta normalizada,

$$
L_i(a)=\frac{1}{s_i}\sum_v K_{iv}|a_v-g_i|.
$$

Para uma subfamília não vazia $J$ dos cenários, define-se seu risco minimax:

$$
\mathcal S_J(K)=\inf_a\max_{i\in J}L_i(a).
$$

O perfil cardinal de obstrução é dado por

$$
\mathfrak O_k(K)=\max_{1\leq |J|\leq k}\mathcal S_J(K),\qquad k=1,\ldots,n.
$$

A ordem crítica de saturação identifica a menor cardinalidade que testemunha o risco global:

$$
\kappa=\min\{k:\mathfrak O_k=\mathfrak O_n\}.
$$

Para $n\geq2$, o excesso coletivo quantifica a diferença entre o risco global e o pior risco pareado:

$$
\Delta_{\mathrm{col}}=\mathfrak O_n-\mathfrak O_2.
$$

Um excesso coletivo positivo demonstra que a análise exclusivamente pareada é insuficiente para caracterizar a dificuldade global naquele modelo.

Na classe estática escalar sob perda absoluta, a teoria estabelece a lei cardinal

$$
\mathfrak O_k\geq\frac{k-1}{\ell-1}\mathfrak O_\ell,
\qquad 2\leq k\leq\ell\leq n.
$$

As extensões vetoriais, adaptativas e robustas possuem hipóteses e leis próprias; essa desigualdade não deve ser transferida automaticamente para qualquer problema de decisão.

### Decisão, dinâmica e risco

A investigação é estendida a classes de políticas $\Pi$, mecanismos incertos $\Theta$ e funcionais de perda $R$:

$$
V^\star=\inf_{\pi\in\Pi}\sup_{\theta\in\Theta}R(\pi,\theta).
$$

O funcional pode representar perda esperada, regret, probabilidade de excedência ou risco de cauda, dependendo do contrato. Para uma perda aleatória $Z$, o CVaR superior de massa de cauda $\alpha\in(0,1]$ é definido por

$$
\operatorname{CVaR}_{\alpha}(Z)=\inf_{\eta\in\mathbb R}\left(\eta+\frac{1}{\alpha}\mathbb E[(Z-\eta)_+]\right).
$$

Em horizonte infinito, o MOBS distingue o desempenho descontado, o custo médio esperado, a distribuição dos ganhos recorrentes e as garantias probabilísticas sobre trajetórias. Esses critérios não são automaticamente equivalentes.

### Geometria algébrica e certificação

As extensões semialgébricas permitem representar problemas com restrições polinomiais, parâmetros racionais ou algébricos, quantificadores alternados e mecanismos estocásticos polinomiais ou racionais. Por exemplo, uma garantia robusta pode ser expressa como

$$
\exists w\in\mathcal P\;\forall\theta\in\Theta:\quad J(w,\theta)\leq z.
$$

Nos contratos suportados, a eliminação de quantificadores permite descrever o conjunto de limiares admissíveis, identificar extremos algébricos e distinguir um ótimo atingido de um ínfimo ou supremo não atingido.

## Funcionalidades

| Linha de investigação | Capacidades disponíveis |
| --- | --- |
| Perfis minimax | Risco global, perfis cardinais, ordem crítica, excesso coletivo e testemunhas de obstrução |
| Geometria da recuperação | Perdas escalares e vetoriais, normas, decomposições convexas e hipergráficos |
| Capacidade representacional | Codificadores compartilhados, múltiplas funções, fases e otimização de representações |
| Otimização combinatória | Seleção de observações, restrições de recursos, algoritmos esparsos e largura de árvore |
| Topologia | Nervos de compatibilidade, filtrações e homologia persistente |
| Aquisição adaptativa | Kernels condicionais, políticas sequenciais, estados ocultos e custos de aquisição |
| Robustez distribucional | Ambiguidade persistente, retangular e não retangular, TV, Wasserstein-1 e KL |
| Aprendizagem e exploração | Identificação de mecanismos, exploração ativa, estimação de POMDPs e detecção de mudanças |
| Regret e alta probabilidade | Regret esperado, probabilístico e contrafactual; quantis, excedências e cotas martingais |
| Risco de cauda | CVaR estático e aninhado, risco por cenário e por mistura adversarial, trajetórias conjuntas |
| Dinâmica causal | Acoplamentos contrafactuais, leis estruturais multi-mundo, independências latentes e retroalimentação temporal |
| Horizonte infinito | Desconto, ganhos recorrentes, custo médio, controladores de memória finita e cotas para classes de histórico completo |
| Síntese robusta | Otimização simultânea de políticas e parâmetros; valores cooperativos, informados e minimax |
| Kernels paramétricos | Famílias afins, polinomiais e racionais; mudanças de suporte, polos e extremos não atingidos |
| Geometria algébrica real | Decisão semialgébrica, identificação automática de ótimos irracionais, isolamento de raízes e CAD integral/parcial |
| Certificados de inviabilidade | Identidades de Farkas, Nullstellensatz e Positivstellensatz; verificação racional de matrizes de Gram |

As funcionalidades são modulares. Cada combinação de métodos deve respeitar os contratos e os limites documentados; a presença de dois módulos não implica a disponibilidade de sua combinação irrestrita.

## Destaque da versão 1.6.54: CAD parcial

A versão atual integra uma decomposição algébrica cilíndrica (CAD) parcial, mantendo a projeção conservadora da versão integral e utilizando poda booleana, encerramento antecipado de quantificadores e levantamento seletivo.

| Controle | CAD integral | CAD parcial | Redução de células |
| --- | ---: | ---: | ---: |
| 18 controles sintéticos (total) | 3.357 | 456 | 86,42% |
| Obstrução coletiva irracional | 2.715 | 117 | 95,69% |

As duas rotas apresentaram resultados matemáticos concordantes nos 18 controles. Os números descrevem a economia de células nessa bateria, não uma garantia universal de aceleração. A projeção integral ainda pode dominar o custo computacional.

Veja a [fundamentação da CAD parcial](docs/CAD_PARCIAL_ALTA_EFICIENCIA.md) e os [resultados comparativos](partial_cad_validation.json).

## Instalação

Requisitos: Python 3.11 ou superior e uma plataforma compatível com as dependências declaradas em [pyproject.toml](pyproject.toml).

```bash
git clone https://github.com/goldenluke/MOBS.git
cd MOBS
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[cad,projection,algebraic]'
python -m mobs --help
```

No Windows, a ativação pelo PowerShell é feita com `.venv\Scripts\Activate.ps1`. Caso a distribuição já tenha sido extraída, execute os comandos na sua raiz, sem clonar novamente.

O pacote básico é instalado com `python -m pip install .`. Os extras acrescentam SymPy para as rotas de projeção e CAD e Z3 para a rota algébrica histórica. A CAD própria não chama Z3, mas depende de SymPy para operações algébricas elementares. Determinados verificadores de identidades racionais funcionam somente com a biblioteca padrão do Python.

Se estiver utilizando o ZIP da versão 1.6.54, também é possível instalar o wheel distribuído:

```bash
python -m pip install 'dist/mobs_minimax-1.6.54-py3-none-any.whl[cad,projection,algebraic]'
```

## Exemplos

### 1. Uma obstrução coletiva invisível aos pares

Três cenários compartilham dois resultados observáveis. Queremos investigar se todos admitem uma regra com perda de no máximo $2/5$.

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

Cada par admite risco de no máximo $1/3$, abaixo da tolerância especificada. O risco global, entretanto, é $1/2$, e o excesso coletivo é $1/6$. A incompatibilidade global não é detectada por uma auditoria limitada a pares.

### 2. Identificação automática de uma obstrução irracional

O controle de independência latente minimiza

$$
\max\left(|p-1/2|,|q-1/2|,pq\right),\qquad (p,q)\in[0,1]^2.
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

```text
{'polynomial': [1, -8, 4], 'root': 1}
attained
[19, 43, 55]
```

O polinômio $4t^2-8t+1$ e sua primeira raiz real representam exatamente $1-\sqrt3/2$. O solucionador identifica o valor sem receber seu polinômio como candidato e sem executar Z3 nessa rota.

### 3. Execução por linha de comando

```bash
python -m mobs run examples/jobs.json --out resultado.json
python -m mobs.verify resultado.json

python -m mobs run examples/partial_cad.json --out resultado_cad.json
python -m mobs.verify resultado_cad.json
```

Outros problemas reproduzíveis estão no diretório [examples/](examples/), incluindo risco de cauda, acoplamentos contrafactuais, síntese de políticas e kernels paramétricos.

## Certificação e reprodutibilidade

O projeto distingue a geração de soluções da verificação de certificados. Dependendo do módulo, uma resposta pode conter testemunhas primais e duais, identidades polinomiais, coberturas racionais, árvores de decisão ou decomposições algébricas reproduzíveis.

| Tipo de certificação | Interpretação |
| --- | --- |
| Exata | Valor, decisão ou propriedade fechada no contrato utilizado |
| Intervalar | Limites inferior e superior verificados, sem pressupor igualdade |
| Inviabilidade | Prova de ausência de solução no domínio especificado |
| Inconclusiva (`unknown`) | Recursos insuficientes ou ausência de certificado conclusivo |

A base de confiança varia entre as rotas. Certificados portáteis de identidade são verificados por aritmética racional; as rotas CAD recompõem a projeção e o levantamento utilizando SymPy; trabalhos algébricos históricos podem utilizar Z3. Isso não equivale a uma formalização integral em um assistente de provas.

### Referência acumulada

| Indicador | Core 1.6.54 |
| --- | ---: |
| Trabalhos computacionais | 1.373 |
| Registros de certificação | 10.089 |
| Registros classificados como exatos | 9.729 |
| Testes aprovados acumulados | 2.241 |
| Trabalhos novos nesta versão | 30 |
| Registros novos nesta versão | 36 (35 exatos) |
| Testes novos executados | 38/38 |
| Comparações CAD integral/parcial | 18/18 concordantes |

Esses números representam trabalhos sintéticos, registros de verificação e testes automatizados, não experimentos científicos independentes. Os trabalhos anteriores foram preservados. Nesta versão, os 38 testes específicos e os 30 novos trabalhos foram executados; os trabalhos novos foram reproduzidos pelo código-fonte e pelo wheel com relatórios idênticos. A regressão histórica integral não foi repetida na 1.6.54.

### Comandos de verificação

```bash
# Bateria específica da versão atual
python -m unittest discover -s tests -p test_partial_cad.py
python -m mobs.verify partial_cad_reference.json
python partial_cad_validation.py

# Verificação da referência consolidada (inclui rotas históricas)
python -m mobs.verify reference.json

# Bateria completa
python -m unittest discover -s tests -v

# Certificados de identidade portáteis, sem bibliotecas externas
python -S -m mobs.verify infeasibility_portable.json

# Integridade dos arquivos da distribuição original
sha256sum -c SHA256SUMS
```

Relatórios: [referência consolidada](reference.json), [referência da CAD parcial](partial_cad_reference.json), [verificação pelo código-fonte](partial_cad_verification.json) e [verificação pelo wheel](partial_cad_wheel_verification.json). O arquivo genérico `verification.json` da distribuição 1.6.54 ainda corresponde à referência acumulada até a versão 1.6.53; para a extensão atual, utilize os relatórios específicos.

O manifesto SHA-256 verifica a integridade da distribuição original. Se este README substituir o arquivo original do ZIP, seu registro deverá ser atualizado para refletir a modificação.

## Estrutura do repositório

```text
MOBS/
├── mobs/                  # Núcleo, contratos, solucionadores e verificadores
│   ├── core.py            # Otimização minimax
│   ├── engine.py          # Composição de trabalhos
│   ├── verify.py          # Verificação de certificados
│   ├── protocol.py        # Serialização e protocolo
│   ├── cli.py             # Interface de linha de comando
│   └── ...                # Extensões matemáticas e benchmarks
├── docs/                  # Teoremas, demonstrações e contratos
├── examples/              # Exemplos reproduzíveis
├── tests/                 # Testes automatizados
├── reference.json         # Referência consolidada
├── pyproject.toml         # Configuração e dependências
└── SHA256SUMS             # Manifesto da distribuição
```

## Documentação

| Tema | Documentos selecionados |
| --- | --- |
| Núcleo e arquitetura | [Núcleo](docs/NUCLEO.md) · [Arquitetura](docs/ARQUITETURA.md) |
| Geometria e representação | [Perdas vetoriais](docs/ITERACAO_2.md) · [Capacidade global](docs/ITERACAO_4.md) · [Topologia](docs/ITERACAO_5.md) |
| Aquisição e robustez | [Aquisição adaptativa](docs/ITERACAO_6.md) · [Leis cardinais adaptativas](docs/LEIS_CARDINAIS_ADAPTATIVAS.md) · [Ambiguidade não retangular](docs/AMBIGUIDADE_NAO_RETANGULAR.md) |
| Aprendizagem | [Aprendizagem de kernels](docs/APRENDIZAGEM_KERNELS.md) · [Exploração contínua](docs/EXPLORACAO_CONTINUA_OTIMA.md) · [Estimação de POMDPs](docs/ESTIMACAO_POMDP_IRRESTRITA.md) |
| Regret e CVaR | [Regret probabilístico endógeno](docs/REGRET_PROBABILISTICO_ENDOGENO.md) · [Regret sem desconto](docs/REGRET_SEM_DESCONTO.md) · [CVaR aninhado](docs/CVAR_DINAMICO_ANINHADO.md) · [CVaR de trajetórias conjuntas](docs/CVAR_MINIMAX_TRAJETORIAS_CONJUNTAS.md) |
| Causalidade | [Acoplamentos contrafactuais](docs/ACOPLAMENTOS_CONTRAFACTUAIS.md) · [Fatorações latentes](docs/FATORACOES_CAUSAIS_INDEPENDENCIAS_LATENTES.md) · [Fatorações dinâmicas](docs/FATORACOES_CAUSAIS_DINAMICAS_GERAIS.md) |
| Otimização assintótica | [Kernels polinomiais](docs/OTIMIZACAO_ASSINTOTICA_KERNELS_POLINOMIAIS.md) · [Políticas e parâmetros](docs/OTIMIZACAO_ASSINTOTICA_POLITICAS_PARAMETROS.md) · [Kernels racionais](docs/OTIMIZACAO_KERNELS_RACIONAIS_GERAIS.md) |
| Decisão algébrica | [Decisão multidimensional](docs/DECISAO_ALGEBRICA_EXATA_MULTIDIMENSIONAL.md) · [Identificação de ótimos](docs/IDENTIFICACAO_AUTOMATICA_OTIMOS_ALGEBRICOS.md) · [CAD integral](docs/ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md) · [CAD parcial](docs/CAD_PARCIAL_ALTA_EFICIENCIA.md) |
| Inviabilidade | [Certificados independentes do Z3](docs/CERTIFICADOS_INVIABILIDADE_INDEPENDENTES_Z3.md) |

O índice completo dos documentos está em [docs/](docs/). O manuscrito de fundamentação é a [Teoria Matemática dos Perfis de Obstrução Minimax (POM)](https://github.com/goldenluke/POM).

## Possíveis linhas de aplicação

A estrutura matemática permite formular problemas de auditoria de representações de inteligência artificial, compressão orientada a múltiplos alvos, seleção de sensores, telecomunicações, robótica, inferência estatística e recuperação de informação em sistemas dinâmicos. Essas são direções de aplicação, não produtos ou resultados empíricos validados pelo Core.

## Escopo e limitações

- As garantias são condicionadas ao kernel, à perda, às observações, aos recursos e à classe de estratégias especificados.
- A enumeração de subfamílias, políticas, suportes e mecanismos pode apresentar crescimento combinatório elevado. A CAD parcial não elimina a complexidade duplamente exponencial de pior caso da eliminação de quantificadores.
- Certificação exata de famílias finitas ou paramétricas não implica solução irrestrita de POMDPs, jogos infinitos ou processos causais gerais. O tratamento de memória ilimitada depende dos teoremas e limites específicos de cada módulo.
- Risco estático, risco aninhado, regret contrafactual e custo médio assintótico são contratos diferentes; não se deve identificar seus resultados sem demonstração.
- A ausência de um certificado encontrado não demonstra factibilidade nem inviabilidade. Limites computacionais são reportados explicitamente.
- O MOBS permanece software de pesquisa. A validação externa, a revisão científica independente, a investigação de prioridade bibliográfica e a formalização em Lean são etapas em aberto.

As próximas direções incluem projeção reduzida por restrições equacionais, CAD local adaptativa, *Cylindrical Algebraic Covering* incremental, propagação certificada por intervalos, paralelização e formalização de certificados.

## Autoria e citação

**Lucas Amaral Dourado** — desenvolvimento da Teoria Matemática dos Perfis de Obstrução Minimax e do MOBS.

Ao citar o software, informe a versão utilizada, o endereço do repositório e, quando pertinente, o contrato matemático e o certificado reproduzido. Sugestão de referência ao software, sem DOI declarado na distribuição:

```text
DOURADO, Lucas Amaral. MOBS — Minimax Obstruction Benchmark Suite.
Core 1.6.54. Software de pesquisa matemática, 2026.
https://github.com/goldenluke/MOBS
```

As técnicas clássicas incorporadas, como minimax, programação linear, CVaR, Positivstellensatz e CAD, possuem literatura própria. As referências correspondentes estão nos documentos matemáticos de cada extensão.

## Licença

MIT


