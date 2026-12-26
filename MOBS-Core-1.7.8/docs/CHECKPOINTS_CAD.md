# Checkpoints persistentes no CAD — MOBS Core 1.7

## Contrato e escopo

O motor opt-in `mobs.cad_checkpoint` implementa retomada por diário de operações concluídas. Suporta eliminação de quantificadores nas rotas integral, parcial, equacional e local, incluindo as heurísticas de aquisição interna das três últimas. As políticas aprendidas ou sintetizadas das versões anteriores não são serializadas por este contrato. Otimização e perfis podem ser reduzidos manualmente a trabalhos de eliminação, mas suas interfaces de alto nível ainda não são retomáveis.

Um estado é um documento JSON canônico com esquema `mobs-cad-checkpoint-1`, versão do contrato e SymPy, modelo completo (fórmula, quantificadores, variáveis livres, limites, rota e opções), registros ordenados, estado `paused` ou `finished`, resultado quando terminado e SHA-256 do corpo. Os registros contêm índice da máquina (subproblema ou fallback), tipo de operação, hash dos argumentos canônicos, trabalho lógico e resultado. Não há pickle, avaliação de código nem restauração da pilha Python.

## Operações e retomada

- `factor`: fatores polinomiais racionais mônicos normalizados, em coordenadas internas do CAD.
- `psc`: fatores adicionados por uma obrigação de subresultantes, agrupados por nível.
- `roots`: raízes reais especializadas, racionais ou codificadas por polinômio inteiro e índice real; `null` para nulificação.
- `sign`: sinal exato de um polinômio em amostra algébrica.

A retomada reconstrói deterministicamente a lógica de controle e repõe os resultados registrados, cobrando novamente **no contador lógico reconstruído** o custo originalmente registrado (não em uma soma de custos de todas as fatias). Não recalcula o corpo das operações registradas. Chamadas internas de uma operação registrada são executadas como parte da operação e não como registros aninhados. Operações que interrompem por limite de recursos não são registradas como concluídas.

O novo motor opt-in usa um diário determinístico em lugar dos caches LRU originais de fatorações, sinais e raízes. Por isso os contadores de trabalho e até a conclusão sob limites muito estreitos podem diferir da rota convencional; a equivalência de retomada é em relação ao motor de checkpoint executado continuamente. Caches de intervalos e campos podem ser reconstruídos. O controle, amostras de setores, contadores e outras operações não registradas podem ser refeitos. Não é um snapshot de toda a memória nem uma retomada no meio de uma operação algébrica atômica.

## Prova de reprodução

Para modelo fixo e execução determinística, suponha que os primeiros k resultados registrados sejam os resultados autênticos. Por indução sobre o fluxo de execução, cada operação seguinte tem os mesmos argumentos canônicos e o mesmo estado lógico relevante. Os resultados puros de fatoração, raízes e sinais são restituídos; nas operações PSC, é restituído o conjunto de fatores novos por nível. As cargas de trabalho lógico e as obrigações não registradas são reproduzidas. Assim, o estado na fronteira do prefixo é equivalente para as operações futuras; a extensão do diário coincide com a execução contínua. A conclusão não se aplica a registros falsos ou a versões não compatíveis do motor.

A prova pressupõe a correção dos operadores CAD anteriores; não demonstra a correção do SymPy nem fornece um kernel formal externo. O verificador recompõe o diário a frio, incluindo a prova algébrica final, e compara o documento completo. Um SHA-256 válido não prova autenticidade ou verdade matemática. A opção `verify_prefix=True` verifica o prefixo antes de utilizá-lo; por padrão a retomada rápida é provisória, e `checkpoint_job` exige replay a frio antes da emissão do trabalho verificável. Dados de origem não confiável não devem ser reutilizados sem verificar o prefixo; nenhum resultado provisório deve ser tratado como certificado. `finished` significa que não há mais trabalho naquela configuração, inclusive se o resultado é `unknown`.

## Orçamentos

Cada chamada recebe um limite de novas operações de diário, distinto de tempo real, memória, número de células e trabalho algébrico. As fatias mantêm a configuração e os limites originais; o contador lógico do motor não é reiniciado como um novo orçamento a cada retomada. Os limites por subproblema e fallback da CAD local/equacional não se tornam um orçamento global compartilhado. Não há extensão do limite original em um checkpoint terminado. Uma operação individual pode ser cara. O teto do diário é 100.000 registros e o limite de arquivo é inferior a 64 MiB. Não há garantia de economia de tempo líquido quando se inclui o replay final; as fatias pequenas podem gerar sobrecarga quadrática de reconstrução de prefixos.

A gravação usa arquivo temporário no mesmo diretório, fsync e substituição atômica. Apenas o último checkpoint gravado é recuperável após interrupção abrupta; não há gravação automática durante uma operação em andamento. O contrato não oferece controle de concorrência para múltiplos escritores no mesmo arquivo. Utilize um único escritor por checkpoint.

## API Python

```python
from mobs.cad_checkpoint import (checkpoint_model, checkpoint_start,
    checkpoint_resume, save_checkpoint, load_checkpoint, verify_checkpoint,
    checkpoint_job)
formula = {'op':'atom','relation':'eq','poly':[
    {'powers':[2],'coefficient':'1'}, {'powers':[0],'coefficient':'-2'}]}
model = checkpoint_model(1, formula, route='equational',
                         acquisition={'max_queries': 8})
cp = checkpoint_start(model, max_new_ops=2)
save_checkpoint('cad-state.json', cp)
# Em outro processo:
cp = load_checkpoint('cad-state.json')
while cp['status'] == 'paused':
    cp = checkpoint_resume(cp, max_new_ops=5)
    save_checkpoint('cad-state.json', cp)
print(verify_checkpoint(cp))
job = checkpoint_job(cp)
```

## CLI

```bash
python -m mobs.cad_checkpoint start examples/cad_checkpoint.json /tmp/cad-state.json --ops 3
python -m mobs.cad_checkpoint resume /tmp/cad-state.json --ops 5
# Repetir resume até finished, se necessário. Para origem não confiável, --verify-prefix.
python -m mobs.cad_checkpoint verify /tmp/cad-state.json
python -m mobs.cad_checkpoint certify /tmp/cad-state.json /tmp/cad-proof.json
python -m mobs.verify /tmp/cad-proof.json
```

## Evidência distribuída

`release/evidence/checkpoint_1.7/` contém especificações, estados intermediários e finais, comparação com a execução contínua, resultados convencionais e trabalhos com certificados. O script `release/checkpoint_controls.py` reproduz a geração a partir da referência 1.6.70 (não execute duas vezes sobre uma referência modificada para medir herança; o script sobrescreve os mesmos nomes de controle). `release/artifacts/logs/checkpoint_tests.log` registra testes específicos. Os números de operações reutilizadas contam ocorrências de registros cujo corpo não foi reexecutado em sucessivas fatias; não são milissegundos nem uma estimativa de aceleração.

## Fronteiras

Snapshot de pilha/estado completo, persistência granular de árvores locais, retomada de aprendizado e síntese de políticas, alteração certificada dos limites, reaproveitamento entre rotas distintas, controle global de tempo/memória, validação externa e benchmarks de velocidade permanecem abertos.
