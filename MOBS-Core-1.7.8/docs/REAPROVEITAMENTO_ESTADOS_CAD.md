# MOBS Core 1.7.2 — Reaproveitamento de estados entre motores CAD

## Contrato

O problema original, a fórmula, os quantificadores, as variáveis livres e os limites declarados devem ser idênticos. A rota de destino deve diferir da de origem. A transferência não confere autoridade lógica a um resultado armazenado: a saída só é certificável após reprodução a frio. A versão do motor e do SymPy fazem parte do contrato de persistência.

## Modalidade I: migração explícita

Seja \(E_k^r\) o estado da rota \(r\) após \(k\) transições. Se as funções de transição de duas rotas coincidem no prefixo comum (após substituir os metadados específicos da rota), então o estado transferido coincide com \(E_k^s\). A prova é por indução no comprimento do prefixo: a inicialização algébrica é comum e cada obrigação concluída tem os mesmos argumentos, efeito e contador, desde que a ordem das variáveis e o operador de projeção sejam compatíveis. O levantamento só pode ser transferido em sua fronteira inicial, antes de escolher células ou avaliar fórmulas. Assim, a indução não pressupõe que estratégias de levantamento distintas tenham o mesmo percurso.

A implementação admite os estados de inserção dos átomos nas três rotas explícitas, desde que a ordem efetiva coincida. Após essa fase, só admite prefixos de projeção integral, inclusive a rota equacional quando não encontrou guarda sintática e iniciou diretamente o fallback completo. A projeção equacional reduzida é rejeitada mesmo quando, incidentalmente, produz o mesmo conjunto de polinômios. Uma tentativa equacional descartada por nulificação também é rejeitada nessa modalidade. A pilha de levantamento já iniciada, as células concluídas e as conclusões terminais não são copiadas. A CAD local e modalidades instrumentadas utilizam o banco da modalidade II.

`migrate_state(source,target_model,verify_prefix=True)` verifica a origem a frio por padrão; o estado retornado pode ser retomado com `cad_state.state_resume`. O parâmetro `verify_prefix=False` não confere status certificado. `explicit_transfer_job` e `verify_explicit_transfer` exigem conclusão ou interrupção registrada e reprodução a frio do destino. O verificador também confirma que o prefixo transferido é exatamente um prefixo do destino.

## Modalidade II: banco de primitivas

Uma operação pura é identificada por uma chave canônica que inclui versão do motor/SymPy, dimensão, ordem efetiva das coordenadas, limites, nome da operação e argumentos completos (polinômios racionais esparsos e amostras algébricas exatas). As primitivas aceitas são `factor`, `sign` e `roots`. A dimensão e ordem pertencem ao subproblema real, não ao índice de execução ou à rota externa. Cada entrada conserva o resultado e o custo lógico contabilizado. Nenhum resultado de PSC (delta de projeção), célula, guarda ou conclusão lógica é transplantado. As obrigações do destino continuam sendo geradas pelo seu próprio motor.

Em cada acerto, a operação algébrica é substituída pelo resultado da origem, com débito integral do trabalho lógico correspondente. Se o custo excederia o trabalho restante, a operação é executada normalmente, preservando a fronteira exata de interrupção. Operações internas a outra primitiva registrada não consultam o banco, de modo que a decomposição dos contadores do diário permanece inalterada. O banco é somente leitura no destino. Resultados interrompidos não são armazenados como primitivas concluídas.

`build_bank` coleta as primitivas durante uma execução da origem, que pode ser pausada após uma quantidade declarada de operações. `save_bank`/`load_bank` persistem o banco como JSON canônico e hash SHA-256; o hash não autentica a validade matemática. `transfer_from_bank` executa o destino sem verificar previamente a origem por padrão; qualquer resultado é provisório até `verify_transfer_job`. A opção `verify_source=True` antecipa a auditoria da origem, mas não substitui a verificação do destino. A auditoria reconstrói o banco a frio, reproduz integralmente o checkpoint do destino sem banco e verifica os contadores de acertos reproduzindo a transferência. A equivalência certificada é relativa ao motor de destino e ao contrato existente, não a um verificador algébrico independente.

## Uso

```python
from mobs.cad_checkpoint import checkpoint_model
from mobs.cad_transfer import build_bank, save_bank, load_bank, transfer_from_bank, verify_transfer_job
f = {"op":"atom", "relation":"eq", "poly":[{"powers":[2],"coefficient":"1"},{"powers":[0],"coefficient":"-2"}]}
a = checkpoint_model(1, f, route="integral")
b = checkpoint_model(1, f, route="equational")
bank = build_bank(a)
save_bank("bank.json", bank)
job = transfer_from_bank(load_bank("bank.json"), b)
report = verify_transfer_job(job)
```

A CLI `python -m mobs.cad_transfer` fornece `bank`, `verify-bank`, `transfer` e `migrate`. Os arquivos de entrada dos modelos usam a mesma estrutura da CLI de checkpoints. Os trabalhos emitidos podem ser auditados via `python -m mobs.verify`.

## Controles e limites

`release/transfer_controls.py` gera 21 trabalhos: 12 pares direcionais no controle quadrático irracional, cinco controles adicionais (parâmetro livre, nulificação, modalidade instrumentada, limite de trabalho e origem pausada) e quatro migrações explícitas. A referência é incrementada pelo script uma única vez; para reproduzir em uma cópia já consolidada, use a opção `--controls-only`. Os 25 testes incluem adulteração com hash recalculado, rejeição de projeções incompatíveis, comparação em todas as fronteiras de projeção de um controle, bloqueio de recálculo de raízes e projeção, e subproblemas locais.

O custo lógico reutilizado não representa segundos poupados e não é deduzido dos limites do destino. A origem e a verificação a frio também custam trabalho. Não há demonstração de ganho líquido de tempo, migração durante uma operação atômica, reaproveitamento de PSC dependentes do estado, transferência de células entre projeções diferentes, mudança arbitrária de coordenadas, banco global de fórmulas diferentes ou orçamento global compartilhado entre motores. A migração adaptativa continua futura.
