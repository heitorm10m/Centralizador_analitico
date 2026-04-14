mode(-1);
funcprot(0);
clear;
clc;

launcher_dir = get_absolute_file_path();
project_root = fullpath(fullfile(launcher_dir, ".."));
src_dir = fullpath(fullfile(project_root, "src"));

module_files = [ ...
    "centralizer_config.sci"; ...
    "core_utils.sci"; ...
    "core_kinematics.sci"; ...
    "core_mechanics.sci"; ...
    "validation.sci"; ...
    "reporting_plotting.sci" ...
];

for i = 1:size(module_files, "*")
    module_file = fullpath(fullfile(src_dir, module_files(i)));
    if ~isfile(module_file) then
        error("Modulo nao encontrado: " + module_file);
    end
    exec(module_file, -1);
end

N_PTS_MODELO = normalizar_n_pts(N_PTS_DEFAULT);
init_pontos_paper(N_PTS_MODELO);
init_tolerancias();

ESQUEMA = 6;
b = 0.030;
h = 0.004;
l = 0.150;
f = 0.015;
E = 210d9;
sigma_adm = 300d6;
TIPO_ENTRADA = "deslocamento";
VALOR_ENTRADA = 0.005;

mprintf("==============================================================\n");
mprintf("  CENTRALIZER BOW-SPRING - Shatskyi et al. (2019)\n");
mprintf("==============================================================\n\n");

resultado = compute_centralizer(ESQUEMA, E, b, h, l, f, sigma_adm, TIPO_ENTRADA, VALOR_ENTRADA, N_PTS_MODELO);
imprimir_relatorio(resultado);
plotar_resultados(resultado);
plotar_curva_rigidez(ESQUEMA, E, b, h, l, f, sigma_adm, 200, N_PTS_MODELO);
todos = comparar_esquemas(E, b, h, l, f, sigma_adm, VALOR_ENTRADA, N_PTS_MODELO);

l_ref = 0.150;
f_ref = 0.1 * l_ref;
h_ref = 0.024 * l_ref;
b_ref = 0.030;
Delta_ref = 0.002;
res_paper = compute_centralizer(ESQUEMA, E, b_ref, h_ref, l_ref, f_ref, sigma_adm, "deslocamento", Delta_ref, N_PTS_MODELO);
plotar_comparacao_paper(res_paper, %t);

mprintf("\nResiduos cinematicos nas extremidades (regressao interna; deve ser ~0):\n");
bc = res_paper.bc_res;
mprintf("  uxL = %+0.3e\n", bc.uxL);
mprintf("  uyL = %+0.3e\n", bc.uyL);
mprintf("  thL = %+0.3e\n", bc.thL);
mprintf("  uxR = %+0.3e\n", bc.uxR);
mprintf("  uyR = %+0.3e\n", bc.uyR);
mprintf("  thR = %+0.3e\n", bc.thR);
mprintf("  dux = %+0.3e\n", bc.dux);
mprintf("  thM = %+0.3e\n", bc.thM);

mprintf("\n==============================================================\n");
mprintf("  VALIDACAO QUANTITATIVA - TODOS OS 6 ESQUEMAS\n");
mprintf("  Referencia externa: Eqs.(10)-(20), Eq.(22), f/l=0.1, h/l=0.024\n");
mprintf("  Regressao interna: campo_cinematico em malha fina (n=%d)\n", N_PTS_MODELO);
mprintf("  Limiares por campo: N,Q,M abs; sig_FP rel; theta,w,u abs\n");
mprintf("  Escopo: comparacao de campos e regressao cinematica; estabilidade tangente,\n");
mprintf("          snap-through e ponto-limite estao fora do escopo.\n");
mprintf("==============================================================\n");
global_pass = %t;
for esq_val = 1:6
    res_val = compute_centralizer(esq_val, E, b_ref, h_ref, l_ref, f_ref, sigma_adm, "deslocamento", Delta_ref, N_PTS_MODELO);
    result = comparar_com_paper(res_val, %f, N_PTS_MODELO);
    grandezas = ["N_P"; "Q_P"; "M_Pl"; "sig_FP"; "th"; "w"; "u"];
    rmse_med = 0.0;
    max_err  = 0.0;
    aprovado = %t;
    for ig = 1:size(grandezas, "*")
        r = result(grandezas(ig));
        rmse_med = rmse_med + r.rmse;
        max_err = max(max_err, r.max_err);
        aprovado = aprovado & (r.status == "APROVADO");
    end
    rmse_med = rmse_med / size(grandezas, "*");
    if ~aprovado then global_pass = %f; end
    if aprovado then flag = "OK"; else flag = "FALHA"; end
    mprintf("  [%s] Esq %d: %-22s  RMSE_med=%0.1e  MaxErr=%0.1e\n", flag, esq_val, pad_right(ESQ_NOME(esq_val),22), rmse_med, max_err);
end
mprintf("==============================================================\n");
if global_pass then
    mprintf("  TODOS OS 6 ESQUEMAS APROVADOS NOS LIMIARES CONFIGURADOS\n");
else
    mprintf("  VERIFICAR LIMIARES E CAMPOS REPROVADOS\n");
end
mprintf("==============================================================\n");
