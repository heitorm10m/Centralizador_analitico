# Centralizador Bow-Spring em SCILAB

## 1. Visão Geral

Este projeto implementa, em SCILAB, um modelo analítico para centralização de revestimento por centralizador do tipo bow-spring. O código atual está modularizado, preserva um wrapper de compatibilidade para o arquivo principal histórico e inclui:

- cálculo mecânico para 6 esquemas de apoio/ligação;
- reconstrução cinemática de `theta(x)`, `w(x)` e `u(x)`;
- geração de gráficos em PNG;
- validação quantitativa;
- regressão formal entre um baseline monolítico congelado e a versão modular atual.

O projeto toma como referência principal:

> Shatskyi et al., *Engineering Solid Mechanics* **7** (2019), 355-366.

## 2. Objetivo do Modelo

O objetivo é calcular a resposta de um centralizador bow-spring para seis esquemas estruturais, cobrindo:

- campos analíticos `N(x)`, `Q(x)` e `M(x)`;
- reconstrução de `theta(x)`, `w(x)` e `u(x)` por integração numérica;
- rigidez radial `C`;
- força de contato `P` e deslocamento `Delta`;
- tensão equivalente máxima `sigma_max`;
- capacidade admissível nominal (`CS`, `P_adm`, `Delta_adm`);
- comparação externa/analítica/nominal para campos de referência;
- regressão interna da reconstrução cinemática.

Os seis esquemas atualmente parametrizados no projeto são:

| Esq. | Nome | Tipo | Deslocamento axial | `C_num` |
|---|---|---|---|---:|
| 1 | Articulado Movel | articulado | livre | 6 |
| 2 | Articulado Fixo | articulado | fixo | 256 |
| 3 | Fundido Movel | fundido | livre | 96/7 |
| 4 | Fundido Fixo | fundido | fixo | 288 |
| 5 | Soldado Movel | soldado | livre | 24 |
| 6 | Soldado Fixo | soldado | fixo | 384 |

## 3. Estrutura do Projeto

Árvore atual do projeto:

```text
centralizer_shatskyi2019_scilab_project/
├─ docs/
├─ outputs/
│  ├─ regression_report.txt
│  ├─ regression_summary.csv
│  └─ images/
│     ├─ comparacao_esquemas.png
│     ├─ comparacao_paper_figs5a10.png
│     ├─ curva_rigidez.png
│     └─ resultado_centralizador.png
├─ scripts/
│  ├─ run_main.sce
│  └─ regression/
│     ├─ centralizer_monolithic_frozen.sce
│     └─ regression_monolithic_vs_modular.sce
└─ src/
   ├─ centralizer_config.sci
   ├─ centralizer_shatskyi2019_main.sce
   ├─ core_kinematics.sci
   ├─ core_mechanics.sci
   ├─ core_utils.sci
   ├─ reporting_plotting.sci
   └─ validation.sci
```

Papel dos arquivos principais:

| Caminho | Papel |
|---|---|
| `scripts/run_main.sce` | ponto de entrada principal; carrega módulos, inicializa referências/tolerâncias e executa o caso padrão |
| `src/centralizer_shatskyi2019_main.sce` | wrapper histórico de compatibilidade; delega para `scripts/run_main.sce` |
| `src/centralizer_config.sci` | metadados globais, diretórios, `N_PTS_DEFAULT`, referências de validação e tolerâncias |
| `src/core_utils.sci` | utilitários genéricos, validadores, convenções de malha e helpers de saída |
| `src/core_kinematics.sci` | reconstrução cinemática, fechamento por BCs e robustez do sistema linear |
| `src/core_mechanics.sci` | metadados dos esquemas, campos `N/Q/M` e `compute_centralizer` |
| `src/validation.sci` | amostragem, referências, tolerâncias e `comparar_com_paper` |
| `src/reporting_plotting.sci` | relatório textual, gráficos e comparação dos 6 esquemas |
| `scripts/regression/regression_monolithic_vs_modular.sce` | regressão formal monolítico vs modular |
| `scripts/regression/centralizer_monolithic_frozen.sce` | baseline monolítico congelado para auditoria de regressão; não participa da execução normal |

Observação: a pasta `docs/` existe na estrutura atual, mas no snapshot atual está vazia.

## 4. Requisitos e Ambiente

O projeto requer uma instalação de SCILAB com suporte a:

- execução de arquivos `.sce` e `.sci` via `exec(...)`;
- composição de caminhos com `get_absolute_file_path()` e `fullfile()`;
- exportação de figuras PNG via `xs2png(...)`;
- primitivas gráficas usadas no projeto (`scf`, `clf`, `subplot`, `plot`, `xgrid`, `xstring`, `bar`, `xtitle`).

Observações de compatibilidade:

- o fluxo de trabalho auditado neste projeto é Windows-centric, com uso de `WScilex-cli.exe` para execuções não interativas;
- os caminhos de saída do projeto são montados de forma robusta a partir da raiz do projeto com `get_absolute_file_path()` e `fullfile()`;
- os scripts do projeto não chamam `quit`; o fechamento da sessão depende do chamador externo.

## 5. Como Executar

### 5.1 Execução padrão

Forma recomendada:

```scilab
exec(fullfile(pwd(), "scripts", "run_main.sce"), -1);
```

ou, com caminho absoluto:

```scilab
exec("C:/Users/heitor.matos/Downloads/centralizer_shatskyi2019_scilab_project/scripts/run_main.sce", -1);
```

O `run_main.sce`:

1. localiza a raiz do projeto;
2. carrega os módulos na ordem:
   `centralizer_config.sci`,
   `core_utils.sci`,
   `core_kinematics.sci`,
   `core_mechanics.sci`,
   `validation.sci`,
   `reporting_plotting.sci`;
3. inicializa `N_PTS_MODELO`, referências e tolerâncias;
4. executa o caso padrão:
   - `ESQUEMA = 6`
   - `b = 0.030 m`
   - `h = 0.004 m`
   - `l = 0.150 m`
   - `f = 0.015 m`
   - `E = 210e9 Pa`
   - `sigma_adm = 300e6 Pa`
   - `TIPO_ENTRADA = "deslocamento"`
   - `VALOR_ENTRADA = 0.005 m`

### 5.2 Execução via wrapper histórico

O arquivo:

```text
src/centralizer_shatskyi2019_main.sce
```

permanece no projeto para compatibilidade com o caminho histórico do “arquivo principal”. Ele apenas delega a execução para `scripts/run_main.sce`.

### 5.3 Onde os PNGs são salvos

As figuras PNG geradas pela execução padrão são sempre salvas em:

```text
outputs/images/
```

## 6. Saídas Geradas

### 6.1 Saídas da execução padrão

| Arquivo | Local | Conteúdo |
|---|---|---|
| `resultado_centralizador.png` | `outputs/images/` | painel completo de resultados do esquema calculado |
| `curva_rigidez.png` | `outputs/images/` | curva `P x Delta` com referências físicas/admissíveis |
| `comparacao_esquemas.png` | `outputs/images/` | comparação dos 6 esquemas |
| `comparacao_paper_figs5a10.png` | `outputs/images/` | painel com grandezas normalizadas e resíduos cinemáticos |

### 6.2 Saídas da regressão formal

| Arquivo | Local | Conteúdo |
|---|---|---|
| `regression_report.txt` | `outputs/` | relatório textual completo da regressão monolítico vs modular |
| `regression_summary.csv` | `outputs/` | resumo tabular por esquema e por campo comparado |

## 7. Formulação Implementada

### 7.1 Núcleo mecânico

O núcleo mecânico está em `src/core_mechanics.sci`.

Pontos principais da implementação:

- a rigidez radial é calculada como `C = C_num * E * J / l^3`;
- a seção transversal usa:
  - `F_s = b * h`
  - `J = b * h^3 / 12`
- o script aceita entrada por:
  - deslocamento (`tipo_entrada = "deslocamento"`)
  - força (`tipo_entrada = "forca"`)
- os campos analíticos `N(x)`, `Q(x)` e `M(x)` são implementados explicitamente para os 6 esquemas em `campo_esquema(...)`.

### 7.2 Reconstrução cinemática

A reconstrução cinemática está em `src/core_kinematics.sci`.

O fluxo implementado é:

1. cálculo de `I1`, `I2` e `I3` por integração cumulativa trapezoidal de `M/EJ`;
2. reconstrução local por:
   - `theta = c1 + I1`
   - `w = c2 + c1*s + I2`
   - `u = c3 - (c2*s + 0.5*c1*s^2 + I3)/R`
3. fechamento das constantes de integração `c1`, `c2`, `c3` por um sistema linear `A*c = bvec`, com tripletos de BCs específicos por esquema.

### 7.3 Robustez numérica da cinemática

O fechamento cinemático inclui verificações defensivas:

- finitude de `A` e `bvec`;
- verificação de posto (`rank`) quando disponível;
- `rcond(A)` quando disponível;
- fallback por determinante escalado quando `rcond` não existir;
- verificação do residual linear `norm(A*c - bvec, 2)`;
- erro explícito para singularidade, mau condicionamento ou residual alto.

### 7.4 Tensões e capacidade admissível

No `compute_centralizer(...)`, a tensão equivalente é montada a partir de:

- contribuição axial `N/F_s`;
- contribuição de flexão `M*(h/2)/J`.

O código usa:

- `sigma_eq = max(abs(s_sup), abs(s_inf))`;
- `sigma_max = max(sigma_eq)`;
- `CS = sigma_adm / sigma_max` quando `sigma_max > 1e-12`;
- `P_adm = P * CS`;
- `Delta_adm = P_adm / C`.

## 8. Hipóteses e Domínio de Validade

O projeto separa explicitamente categorias conceitualmente diferentes.

| Categoria | Implementação no projeto | Leitura correta |
|---|---|---|
| Hipótese do modelo | `(f/l)^2 << 1` | hipótese analítica de arco raso |
| Critério interno do software | `(f/l)^2 < 0.0625` | limite operacional interno; não é constante universal do paper |
| Hipótese do modelo | `h/R << 1` | hipótese de viga curva delgada |
| Critério interno do software | `h/R < 0.10` | limite operacional interno |
| Hipótese do modelo | `max|theta| << 1` | hipótese de pequenas rotações |
| Critério interno do software | `max|theta| < 0.175 rad` | limite operacional interno para pequenas rotações |
| Restrição geométrica física | `|Delta| < f` | evita achatamento completo; não define linearidade por si só |
| Critério resistente nominal | `sigma_max <= sigma_adm` | verificação nominal baseada na Eq. (22) |
| Limitação metodológica declarada | estabilidade tangente, snap-through e ponto-limite | fora do escopo do projeto |

Consequências documentadas no código:

- a curva `P x Delta` é apenas visualização e não deve ser interpretada como prova de linearidade;
- o projeto não declara verificação de estabilidade não linear global;
- o diagnóstico final do `compute_centralizer(...)` é um diagnóstico dentro do domínio operacional implementado.

## 9. Validação

### 9.1 Separação entre validação externa e regressão interna

O projeto documenta explicitamente:

- `N/P`, `Q/P`, `M/(P*l)` e `sig_FP` como comparação externa/analítica/nominal;
- `theta`, `w` e `u` como regressão interna da reconstrução cinemática em malha fina.

Importante:

- o projeto **não** afirma validação externa independente para `theta`, `w` e `u`;
- o README segue essa distinção tal como ela aparece nos módulos e nos relatórios do projeto.

### 9.2 Geometria de referência da validação

Na inicialização de `PONTOS_PAPER`, o projeto usa:

- `l_ref = 0.150 m`
- `f_ref = 0.1 * l_ref`
- `h_ref = 0.024 * l_ref`
- `b_ref = 0.030 m`
- `E_ref = 210e9 Pa`
- `Delta_ref = 0.002 m`

O bloco final de validação do `run_main.sce` imprime:

- referência externa: `Eqs.(10)-(20), Eq.(22), f/l=0.1, h/l=0.024`
- regressão interna: `campo_cinematico em malha fina (n=8001)`

### 9.3 Limiares por campo

Os limiares estão em `init_tolerancias()`:

| Campo | RMSE | Máximo | Tipo de erro conforme implementação |
|---|---:|---:|---|
| `N_P` | `5e-4` | `1e-3` | absoluto no espaço normalizado |
| `Q_P` | `5e-4` | `1e-3` | absoluto no espaço normalizado |
| `M_Pl` | `5e-4` | `1e-3` | absoluto no espaço normalizado |
| `sig_FP` | `5e-4` | `1e-3` | relativo (`norm_ref = max(abs(ref), 1e-6)`) |
| `th` | `5e-3` | `1e-2` | absoluto no espaço normalizado |
| `w` | `5e-3` | `1e-2` | absoluto no espaço normalizado |
| `u` | `5e-3` | `1e-2` | absoluto no espaço normalizado |

### 9.4 Resultado atual da validação

No estado atual do projeto:

- os 6 esquemas passam no bloco final de validação;
- o relatório padrão imprime `TODOS OS 6 ESQUEMAS APROVADOS NOS LIMIARES CONFIGURADOS`.

### 9.5 Regressão formal entre monolítico e modular

Há uma regressão formal em:

```text
scripts/regression/regression_monolithic_vs_modular.sce
```

Ela compara, para os 6 esquemas:

- `C`
- `P`
- `Delta`
- `sigma_max`
- `x_max`
- `max|theta|`
- `max|w|`
- `max|u|`
- status global de `comparar_com_paper`
- `RMSE médio`
- `MaxErr`

O baseline é:

```text
scripts/regression/centralizer_monolithic_frozen.sce
```

Esse arquivo está documentado no próprio cabeçalho como um baseline monolítico congelado, reconstruído a partir da última versão monolítica que permaneceu em `NO_DIFF` em relação ao modular.

Resultado atualmente confirmado em `outputs/regression_report.txt`:

- `PASS`
- sem diferenças detectadas nos campos comparados
- maior diferença numérica reportada: `0.0000000000000000e+00`

## 10. Convenções Numéricas Relevantes

O projeto adota as seguintes convenções:

- `N_PTS_DEFAULT = 8001`;
- a malha é forçada a ser ímpar por `normalizar_n_pts(...)`;
- o motivo é explícito no código:
  - garantir que `x = 0` pertença à malha;
  - garantir avaliação central da Heaviside;
- `heaviside_local(0) = 0.5`;
- o domínio espacial é montado como `linspace(-l, l, n_pts)'`;
- a integração cumulativa usa um trapézio local (`cumtrapz_local`), não uma chamada externa implícita.

## 11. Arquitetura Modular

| Módulo | Responsabilidade principal |
|---|---|
| `centralizer_config.sci` | configuração global, metadados, referências e tolerâncias |
| `core_utils.sci` | utilidades, validação de entrada, caminhos e saídas |
| `core_kinematics.sci` | reconstrução cinemática e robustez do fechamento |
| `core_mechanics.sci` | mecânica principal e relatório de verificações do modelo |
| `validation.sci` | referências, amostragem e validação quantitativa |
| `reporting_plotting.sci` | relatórios, gráficos e comparação de esquemas |

A separação modular atual preserva:

- a distinção entre comparação externa/analítica/nominal e regressão interna;
- os comentários metodológicos importantes;
- as mensagens de erro claras;
- o wrapper histórico de compatibilidade.

## 12. Limitações Conhecidas

Listadas somente quando efetivamente documentadas no código/projeto:

- estabilidade tangente, snap-through e ponto-limite estão fora do escopo;
- `theta`, `w` e `u` não são apresentados como validação externa independente;
- o gráfico `P x Delta` não deve ser interpretado como prova de linearidade;
- o painel geométrico em `plotar_resultados(...)` é explicitamente rotulado como ilustrativo.

## 13. Próximos Passos Sugeridos

Sugestões compatíveis com a estrutura atual do projeto:

- documentar casos adicionais ou notas de derivação na pasta `docs/`, hoje vazia;
- incorporar a execução da regressão formal ao checklist de liberação técnica do projeto;
- acrescentar novos casos de entrada mantendo o mesmo arcabouço de validação e regressão já existente.

Estas sugestões são organizacionais; não implicam mudança na física atualmente implementada.

## 14. Referências

1. Shatskyi et al., *Engineering Solid Mechanics* **7** (2019), 355-366.

