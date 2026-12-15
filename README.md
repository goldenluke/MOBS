# MOBS — Minimax Obstruction Benchmark Suite

**Uma biblioteca de pesquisa para quantificar, compreender e certificar os limites matemáticos da recuperação de informação.**

MOBS é um núcleo computacional independente de domínio, fundamentado na **Teoria Matemática dos Perfis de Obstrução Minimax**. Ele investiga quanto erro permanece inevitável quando uma representação, um canal de observação ou um processo de aquisição não contém informação suficiente para recuperar um alvo.

Em vez de avaliar apenas um estimador escolhido, o MOBS busca limites sobre **todos os estimadores ou políticas admissíveis no modelo matemático declarado**. O projeto combina teoria minimax, geometria convexa, otimização, teoria da informação, processos estocásticos, robustez distribucional e certificação racional.

> **Versão 1.6.13:** leis cardinais multiplicativas robustas, testemunhas adversariais agrupadas por cenário e transferência de limites sob restrições de recursos.

[Fundamentos](#fundamentos-matemáticos) · [Recursos](#recursos) · [Instalação](#instalação) · [Exemplo rápido](#exemplo-rápido) · [Reprodutibilidade](#reprodutibilidade-e-certificação) · [Documentação](#documentação-matemática) · [Licença](#licença-e-citação)

## Por que MOBS?

Um algoritmo pode apresentar erro elevado por ser inadequado ou porque a própria informação disponível impede uma recuperação melhor. O MOBS ajuda a distinguir essas situações, dentro de um modelo explícito de observação, perda e admissibilidade.

As perguntas centrais são:

- **Recuperabilidade:** qual é o menor erro garantível no pior cenário?
- **Obstrução coletiva:** problemas envolvendo poucos cenários conseguem revelar a dificuldade global?
- **Capacidade:** quanta informação precisa ser preservada por uma representação?
- **Aquisição:** qual observação adquirir e quando parar?
- **Robustez:** quais garantias permanecem quando o processo é incerto?
- **Aprendibilidade:** quais kernels podem ser identificados e que incerteza permanece após a coleta de dados?

O núcleo não pressupõe uma área de aplicação específica. As entradas são objetos matemáticos — matrizes estocásticas, alvos, escalas, perdas, kernels condicionais, recursos e conjuntos de ambiguidade. Os benchmarks distribuídos são exclusivamente abstratos e sintéticos.

## Fundamentos matemáticos

### Risco minimax e perfil de obstrução

Considere uma matriz estocástica $K$, cenários $i\in I=\{1,\ldots,n\}$, resultados observáveis $v$, alvos escalares $g_i$ e escalas positivas $s_i$. O risco de um decodificador $a$ é

$$
L_i(a)=\frac{1}{s_i}\sum_v K_{iv}|a_v-g_i|.
$$

Para uma subfamília não vazia $J\subseteq I$, define-se o risco minimax:

$$
\mathcal S_J(K)=\inf_a\max_{i\in J}L_i(a).
$$

O **perfil cardinal de obstrução minimax** descreve como a dificuldade cresce com o número de cenários:

$$
\mathfrak O_k(K)=\max_{1\le |J|\le k}\mathcal S_J(K),\qquad 1\le k\le n.
$$

A ordem crítica e o excesso coletivo são dados por

$$
\kappa=\min\{k:\mathfrak O_k=\mathfrak O_n\},\qquad
\Delta=\mathfrak O_n-\mathfrak O_2\quad(n\ge2).
$$

Um caso importante ocorre quando o risco pareado está abaixo de uma tolerância, mas o risco global a ultrapassa. Nesse caso, uma auditoria exclusivamente pareada não detecta toda a obstrução.

### Perfis adaptativos e robustos

Quando a aquisição é uma decisão, a política $\pi$ pode escolher ações em função do histórico observado. Se o kernel $M$ pertence a uma classe de ambiguidade $\mathcal U$, a formulação robusta é

$$
V_{\mathcal U}(J)=\inf_{\pi\in\Pi_J}\max_{i\in J}\sup_{M\in\mathcal U}R_i(\pi,M),
$$

$$
\mathfrak A_k(\mathcal U)=\max_{1\le |J|\le k} V_{\mathcal U}(J).
$$

O espaço $\Pi_J$ incorpora os contratos de aquisição e recursos do problema. O MOBS distingue ambiguidade persistente, retangular por linha e contínua não retangular, evitando tratá-las como equivalentes.

### Leis cardinais

A teoria relaciona obstruções de ordens diferentes. Para recuperação estática escalar sob perda absoluta, a lei cardinal é

$$
\mathfrak O_k\ge\frac{k-1}{\ell-1}\mathfrak O_\ell,
\qquad 2\le k\le\ell\le n.
$$

Na classe adaptativa robusta finita, com $q$ planos determinísticos de aquisição e parada, dimensão de ação $r$ e $d=q(r+1)$, a extensão binomial estabelece

$$
\mathfrak A_k(\mathcal U)\ge
\frac{\binom{k-1}{d-1}}{\binom{\ell-1}{d-1}}\mathfrak A_\ell(\mathcal U),
\qquad d\le k\le\ell\le n.
$$

Para L1 separável, pode-se usar $d=2q$. A lei requer estrutura observacional comum, perdas convexas poliédricas não negativas, horizonte finito e políticas com recordação perfeita e aleatorização privada; a forma multiplicativa pura não pressupõe restrições adicionais de custo esperado por cenário. Para problemas com essas restrições, o projeto dispõe de correções duais específicas.

As demonstrações, contraexemplos e hipóteses detalhadas estão em [docs/](docs/), especialmente em [LEIS_CARDINAIS_ROBUSTAS.md](docs/LEIS_CARDINAIS_ROBUSTAS.md).

## Recursos

| Área | Funcionalidades |
| --- | --- |
| Obstrução minimax | Risco global, perfis cardinais, discordância pareado/global e ordens críticas |
| Geometria vetorial | Perdas L1, L∞ e convexas poliédricas racionais; decomposições balanceadas e hipergrafos |
| Representação e capacidade | Codificadores estocásticos compartilhados, múltiplas funções, fases e limites globais de capacidade |
| Otimização combinatória | Seleção de observações, intervenção ideal, orçamento e geração de cortes |
| Dinâmica e topologia | Obstruções multifásicas, filtrações, nervos e homologia persistente |
| Aquisição adaptativa | Decisões condicionais, parada, estados ocultos variáveis e comparação com sequências fixas |
| Recursos | Orçamento rígido, penalização de custo e restrições de custo esperado nos modelos suportados |
| Horizonte infinito | Objetivo descontado, prefixos adaptativos e controladores de memória finita |
| Robustez distribucional | Catálogos persistentes, incerteza retangular, TV, Wasserstein-1 e duas orientações de KL |
| Ambiguidade contínua | Segmentos afins persistentes; certificados de Bernstein no horizonte finito e estabilidade descontada no infinito |
| Aprendizagem | Estimação por contagens rotuladas, regiões de confiança, identificação de catálogos ocultos e equivalência observacional |
| Complexidade parametrizada | Perfis esparsos por posto, poda por testemunhas e densidades hipergáficas por cobertura de vértices |
| Certificação | Cotas primal-dual, provas de inviabilidade, testemunhas adversariais e verificação racional |

As funcionalidades são modulares. A presença de dois recursos na tabela não significa que todas as combinações entre eles já tenham sido implementadas.

## Instalação

**Requisitos:** Python 3.11 ou superior. As dependências diretas do solucionador na versão 1.6.13 são `numpy==2.3.5` e `scipy==1.17.0`.

Na raiz do repositório ou da distribuição extraída:

```bash
python -m venv .venv
```

Ative o ambiente virtual:

```bash
# Linux / macOS
source .venv/bin/activate
```

```powershell
# Windows PowerShell
.venv\Scripts\Activate.ps1
```

Instale o pacote:

```bash
python -m pip install .
python -m mobs --help
```

Alternativamente, na distribuição que contém o wheel:

```bash
python -m pip install dist/mobs_minimax-1.6.13-py3-none-any.whl
```

Não é necessário instalar NumPy ou SciPy para verificar a referência diretamente a partir da raiz do código-fonte com `python -S`.

## Exemplo rápido

O exemplo a seguir usa três cenários, dois resultados observáveis e alvos binários. O primeiro cenário produz ambos os resultados com a mesma probabilidade; os outros dois são determinísticos.

```python
from mobs.engine import audit
from mobs.verify import verify_job

K = [
    ["1/2", "1/2"],
    [1, 0],
    [0, 1],
]
g = [0, 1, 1]

job = audit(K, g, mode="full", threshold="2/5")
report = verify_job(job)["summary"]

print("Perfil:", [tuple(map(str, level)) for level in report["profile"]])
print("Risco global:", tuple(map(str, report["risk"])))
print("Ordem crítica:", report["kappa"])
print("Excesso coletivo:", tuple(map(str, report["excess"])))
print("Discordância:", report["discordance"])
```

Saída:

```text
Perfil: [('0', '0'), ('1/3', '1/3'), ('1/2', '1/2')]
Risco global: ('1/2', '1/2')
Ordem crítica: 3
Excesso coletivo: ('1/6', '1/6')
Discordância: certified
```

O risco pareado é $1/3$, mas o risco global é $1/2$. Assim, para a tolerância $2/5$, todos os pares são aceitáveis, enquanto o problema completo não é. O certificado demonstra uma obstrução coletiva, não apenas uma falha de um estimador particular.

### Exemplo robusto

```python
from mobs.conditional import conditional_robust
from mobs.conditional_benchmark import reveal
from mobs.verify import verify_job

job = conditional_robust(
    [reveal()],
    [[0], [1]],
    ambiguity="tv",
    radius="1/4",
)

report = verify_job(job)
print(tuple(map(str, report["bounds"])))
# ('1/4', '1/4')
```

Nesse controle sintético, um kernel nominalmente perfeito passa a apresentar risco robusto minimax de $1/4$ devido à ambiguidade condicional.

## Interface de linha de comando

O MOBS aceita trabalhos JSON com entradas racionais representadas por inteiros ou strings, como `"1/4"`.

```bash
# Auditoria e exemplos básicos
python -m mobs run examples/jobs.json --out resultado.json

# Aquisição adaptativa e dinâmica de estados
python -m mobs run examples/dynamic.json --out dinamico.json

# Wasserstein e KL
python -m mobs run examples/divergence.json --out divergencia.json

# Leis cardinais robustas
python -m mobs run examples/robust_cardinal.json --out leis.json

# Verificar um resultado
python -S -m mobs.verify leis.json
```

Os caminhos de saída devem apontar para arquivos novos. Os exemplos completos e os contratos de entrada encontram-se em [examples/](examples/) e [docs/NUCLEO.md](docs/NUCLEO.md).

## Reprodutibilidade e certificação

A arquitetura separa a geração de propostas numéricas da verificação matemática. Os solucionadores podem utilizar programação linear, aproximações e reconstrução racional; o verificador reconstitui os limites e as condições de admissibilidade sem depender do solucionador numérico.

Para um problema minimax, a certificação estabelece

$$
D\le V\le U.
$$

- **$D$**: limite inferior obtido de priors, testemunhas, relaxações ou argumentos duais.
- **$U$**: limite superior obtido de uma solução admissível.
- **$D=U$**: igualdade exata que certifica o ótimo do modelo.
- **$D<U$**: intervalo certificado, preservado sem declarar um ótimo exato.

Em problemas restritos, inviabilidade demonstrada é distinta de ausência de uma solução factível certificada.

```bash
# Verificar a referência distribuída
python -S -m mobs.verify reference.json

# Executar os testes automatizados
python -m unittest discover -s tests -v

# Regenerar e verificar a referência
python -m mobs benchmark --out referencia_nova.json
python -S -m mobs.verify referencia_nova.json
```

Para verificar a integridade da distribuição original, em sistemas que disponham de `sha256sum`:

```bash
sha256sum -c SHA256SUMS
```

O manifesto verifica integridade dos arquivos, não autoria, validade científica externa ou adequação do modelo. Se arquivos da distribuição forem alterados, incluindo este README, o manifesto original precisará ser atualizado para refletir a nova distribuição.

### Referência computacional — versão 1.6.13

| Indicador | Resultado registrado |
| --- | ---: |
| Trabalhos computacionais | **284** |
| Registros de certificados | **4.008** |
| Certificados com igualdade racional exata | **3.938** |
| Testes automatizados aprovados | **438/438** |
| Trabalhos anteriores regenerados sem diferenças | **267/267** |

Fontes reproduzíveis: [reference.json](reference.json), [verification.json](verification.json), [tests.log](tests.log) e [robust_cardinal_statistics.json](robust_cardinal_statistics.json).

Essas contagens incluem subproblemas e certificados relacionados. Não representam experimentos científicos independentes, validação empírica externa ou provas formais em Lean.

## Estrutura do projeto

```text
mobs/
├── core.py                    # Minimax escalar e certificados
├── engine.py                  # Composição de trabalhos
├── vector.py                  # Geometria poliédrica
├── combinatorial.py           # Seleção e intervenção
├── global_capacity.py         # Capacidade representacional
├── topology.py                # Obstruções multifásicas
├── adaptive.py                # Aquisição adaptativa
├── dynamic.py                 # Estados ocultos dinâmicos
├── infinite.py                # Horizonte infinito descontado
├── expected.py                # Restrições de custo esperado
├── adaptive_profile.py        # Perfis cardinais adaptativos
├── cardinal_law.py            # Leis cardinais
├── vector_adaptive.py         # Recuperação adaptativa vetorial
├── conditional.py             # Kernels condicionais incertos
├── sparse_profile.py           # Perfis por posto e poda
├── cover_profile.py            # Densidades hipergáficas
├── nonrectangular.py          # Ambiguidade contínua persistente
├── robust_infinite.py          # Horizonte infinito robusto
├── learning.py                 # Aprendizagem e identificabilidade
├── divergence.py               # Wasserstein e KL
├── robust_cardinal.py          # Leis cardinais robustas
├── verify.py                   # Entrada do verificador racional
├── verify_*.py                 # Verificadores especializados
├── *_contract.py               # Contratos matemáticos
└── cli.py                      # Interface de linha de comando

docs/                           # Teoria, provas e limitações
examples/                       # Entradas reproduzíveis
tests/                          # Testes automatizados
reference.json                  # Referência computacional
verification.json               # Relatório verificado
tests.log                       # Registro dos testes
pyproject.toml                  # Metadados do pacote
```

## Documentação matemática

| Tema | Documento |
| --- | --- |
| Núcleo, contratos e arquitetura | [Núcleo](docs/NUCLEO.md) · [Arquitetura](docs/ARQUITETURA.md) |
| Aquisição, robustez e desenho | [Iteração 1](docs/ITERACAO_1.md) |
| Geometria vetorial e hipergrafos | [Iteração 2](docs/ITERACAO_2.md) |
| Otimização combinatória | [Iteração 3](docs/ITERACAO_3.md) |
| Capacidade global | [Iteração 4](docs/ITERACAO_4.md) |
| Dinâmica e topologia | [Iteração 5](docs/ITERACAO_5.md) |
| Aquisição adaptativa | [Iteração 6](docs/ITERACAO_6.md) |
| Estado oculto e horizonte infinito | [Estado dinâmico](docs/ESTADO_DINAMICO.md) · [Horizonte infinito](docs/HORIZONTE_INFINITO.md) |
| Restrições de recursos | [Custo esperado](docs/CUSTO_ESPERADO.md) |
| Perfis e leis adaptativas | [Perfis](docs/PERFIS_ADAPTATIVOS.md) · [Leis cardinais](docs/LEIS_CARDINAIS_ADAPTATIVAS.md) · [Perfis vetoriais](docs/PERFIS_ADAPTATIVOS_VETORIAIS.md) |
| Robustez condicional | [Kernels incertos](docs/KERNELS_CONDICIONAIS_INCERTOS.md) |
| Complexidade parametrizada | [Perfis subexponenciais](docs/PERFIS_SUBEXPONENCIAIS.md) |
| Ambiguidade persistente contínua | [Ambiguidade não retangular](docs/AMBIGUIDADE_NAO_RETANGULAR.md) |
| Processos infinitos incertos | [Horizonte infinito robusto](docs/HORIZONTE_INFINITO_ROBUSTO.md) |
| Inferência e aprendizagem | [Aprendizagem de kernels](docs/APRENDIZAGEM_KERNELS.md) |
| Geometria distribucional | [Wasserstein e KL](docs/WASSERSTEIN_KL.md) |
| Leis robustas | [Leis cardinais robustas](docs/LEIS_CARDINAIS_ROBUSTAS.md) |

## Escopo científico e limitações

MOBS é software de pesquisa. Os resultados certificados são condicionais às hipóteses do modelo, à função de perda, à classe de políticas e aos conjuntos de incerteza declarados.

- Os algoritmos não garantem fechamento exato de todos os problemas. Limites de busca e gaps são tratados explicitamente.
- A enumeração de perfis completos pode ser exponencial; as reduções subexponenciais dependem de condições estruturais, como posto pequeno ou cobertura reduzida.
- As garantias estatísticas pressupõem protocolos específicos de coleta e estacionariedade. A pertinência do kernel verdadeiro ao conjunto de confiança não é verificada pelo otimizador.
- A incerteza retangular pode eliminar dependências persistentes importantes; a escolha da classe de ambiguidade é parte do modelo.
- A avaliação de certas caudas robustas infinitas admite informação adversarial adicional e pode ser conservadora.
- Perdas vetoriais gerais suaves, norma L2 exata, ambiguidade multidimensional geral, custo médio robusto e formalização Lean ainda não estão implementados.
- A certificação racional não substitui revisão científica externa. Não se reivindica prioridade bibliográfica nem validação empírica externa.

## Direções de pesquisa

- Acoplamento ótimo de testemunhas e coeficientes cardinais robustos mais fortes.
- Perfis vetoriais e robustos esparsos; algoritmos parametrizados por largura de árvore.
- Ambiguidade multidimensional e geometria algébrica da incerteza.
- Leis cardinais em horizonte infinito e regimes assintóticos sem desconto.
- Aprendizagem ativa de kernels, exploração informacional e estimação sob estados ocultos.
- Formalização matemática e revisão independente dos certificados.

A evolução do Core procura incorporar resultados abstratos, acompanhados de hipóteses explícitas, demonstrações, implementação, verificação e regressão dos resultados anteriores.

## Licença

MIT.
