# MOBS — Minimax Obstruction Benchmark Suite

**Fundamentos matemáticos e certificação computacional dos limites da recuperação de informação, da aprendizagem e da decisão sob incerteza.**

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

## Funcionalidades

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
python -m pip install dist/mobs_minimax-1.6.29-py3-none-any.whl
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
python -S -m mobs.verify resultado.json

python -m mobs run examples/tail_regret.json --out resultado_cauda.json
python -S -m mobs.verify resultado_cauda.json
```

Os arquivos em [examples/](examples/) utilizam o protocolo JSON `mobs-1.0`. A CLI também permite auditoria de tabelas CSV e importação de contagens. Use nomes de saída novos para não sobrescrever referências existentes. Os formatos e contratos estão em [docs/NUCLEO.md](docs/NUCLEO.md).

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

### Referência da versão 1.6.29

| Indicador | Resultado registrado na distribuição |
| --- | ---: |
| Trabalhos computacionais | 640 |
| Registros de certificação | 6.522 |
| Registros classificados como exatos | 6.309 |
| Testes automatizados aprovados | 1.022 |
| Trabalhos herdados preservados e reverificados | 616 |

Fonte: [verification.json](verification.json), [tests.log](tests.log) e [tail_regret_statistics.json](tail_regret_statistics.json). A regressão integral registrada executou 1.022 testes em 143,814 segundos. A contagem inclui certificados aninhados, subproblemas e cálculos exatos de cotas; não representa 6.522 experimentos científicos independentes. Exatidão de um certificado de desigualdade não significa que todo problema relacionado tenha ótimo fechado.

### Reproduzir e verificar

```bash
# Verificar a referência distribuída sem carregar bibliotecas de otimização
python -S -m mobs.verify reference.json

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
| Decisão e regret | [Minimização ótima de regret](docs/MINIMIZACAO_OTIMA_REGRET.md) · [Adversários endógenos](docs/ADVERSARIOS_ENDOGENOS.md) · [Regret de alta probabilidade](docs/REGRET_ALTA_PROBABILIDADE.md) |

## Escopo científico e limitações

MOBS é software de pesquisa, não uma solução universal para aprendizagem ou tomada de decisão. Toda garantia é condicional ao modelo, à perda, aos recursos, à classe de políticas e à incerteza especificados.

- Perfis completos e árvores de políticas podem crescer exponencialmente. Algoritmos esparsos e parametrizados dependem de propriedades estruturais específicas; não eliminam a complexidade geral.
- A reconstrução racional e a busca por certificados algébricos podem não fechar o intervalo. A busca de Gram não constitui uma hierarquia SOS completa.
- Estimação irrestrita significa kernels livres **dentro de dimensões finitas delimitadas**, não identificação universal de estados ocultos ou de qualquer processo estocástico. Equivalência observacional e deriva irrestrita podem tornar a recuperação impossível.
- Garantias estatísticas exigem hipóteses explícitas de coleta, previsibilidade, independência, permutabilidade ou deriva, conforme o módulo. Ausência de alarme não demonstra ausência de mudança.
- Ambiguidade persistente, retangular e causal são classes diferentes. Custo médio pontual, custo médio uniforme e limite descontado normalizado não são automaticamente equivalentes.
- Regret esperado não implica regret sublinear de alta probabilidade. Um comparador independente não equivale a um comparador contrafactual que compartilha a mesma aleatoriedade.
- Os benchmarks não constituem validação empírica externa. A revisão científica independente, a investigação de prioridade bibliográfica e a formalização em Lean permanecem pendentes.

## Direções de pesquisa

A continuidade do projeto inclui otimização geral de CVaR, risco de cauda sob adversários endógenos, acoplamentos contrafactuais, garantias probabilísticas em horizonte infinito sem desconto, aprendizagem sobre classes irrestritas de processos, redução de complexidade e formalização dos certificados. São direções em aberto, não funcionalidades prometidas como concluídas.

## Licença e citação

MIT.
