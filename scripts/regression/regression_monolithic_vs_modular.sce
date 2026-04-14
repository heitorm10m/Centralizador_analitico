mode(-1);
funcprot(0);

reg_dir = get_absolute_file_path();
project_root = fullpath(fullfile(reg_dir, "..", ".."));
src_dir = fullpath(fullfile(project_root, "src"));
outputs_dir = fullpath(fullfile(project_root, "outputs"));
report_path = fullpath(fullfile(outputs_dir, "regression_report.txt"));
csv_path = fullpath(fullfile(outputs_dir, "regression_summary.csv"));
baseline_file = fullpath(fullfile(reg_dir, "centralizer_monolithic_frozen.sce"));
module_files = [ ...
    "centralizer_config.sci"; ...
    "core_utils.sci"; ...
    "core_kinematics.sci"; ...
    "core_mechanics.sci"; ...
    "validation.sci"; ...
    "reporting_plotting.sci" ...
];

function reg_ensure_dir(path_dir)
    if ~isdir(path_dir) then
        mkdir(path_dir);
    end
endfunction

function s = reg_bool(flag)
    if flag then
        s = "PASS";
    else
        s = "FAIL";
    end
endfunction

function s = reg_bool01(flag)
    if flag then
        s = "1";
    else
        s = "0";
    end
endfunction

function timestamp = reg_timestamp()
    dt = getdate();
    timestamp = date() + msprintf(" %02d:%02d:%02d", dt(7), dt(8), dt(9));
endfunction

function [global_ok, rmse_med, max_err] = reg_resumir_validacao(result)
    grandezas = ["N_P"; "Q_P"; "M_Pl"; "sig_FP"; "th"; "w"; "u"];
    global_ok = %t;
    rmse_med = 0.0;
    max_err = 0.0;
    for ig = 1:size(grandezas, "*")
        r = result(grandezas(ig));
        global_ok = global_ok & (r.status == "APROVADO");
        rmse_med = rmse_med + r.rmse;
        max_err = max(max_err, r.max_err);
    end
    rmse_med = rmse_med / size(grandezas, "*");
endfunction

function suite = reg_coletar_suite(tag_impl)
    global N_PTS_DEFAULT;
    E = 210d9;
    sigma_adm = 300d6;

    b_main = 0.030;
    h_main = 0.004;
    l_main = 0.150;
    f_main = 0.015;
    Delta_main = 0.005;

    l_ref = 0.150;
    f_ref = 0.1 * l_ref;
    h_ref = 0.024 * l_ref;
    b_ref = 0.030;
    Delta_ref = 0.002;

    N_PTS_MODELO = normalizar_n_pts(N_PTS_DEFAULT);
    init_pontos_paper(N_PTS_MODELO);
    init_tolerancias();

    dados = struct();
    for esq = 1:6
        res_main = compute_centralizer(esq, E, b_main, h_main, l_main, f_main, sigma_adm, "deslocamento", Delta_main, N_PTS_MODELO);
        res_val = compute_centralizer(esq, E, b_ref, h_ref, l_ref, f_ref, sigma_adm, "deslocamento", Delta_ref, N_PTS_MODELO);
        validacao = comparar_com_paper(res_val, %f, N_PTS_MODELO);
        [valid_ok, rmse_med, max_err] = reg_resumir_validacao(validacao);

        key = "e" + string(esq);
        dados(key) = struct( ...
            "nome", res_main.nome, ...
            "C", res_main.C, ...
            "P", res_main.P, ...
            "Delta", res_main.Delta, ...
            "sigma_max", res_main.sigma_max, ...
            "x_max", res_main.x_max, ...
            "max_theta_abs", max(abs(res_main.theta)), ...
            "max_w_abs", max(abs(res_main.w)), ...
            "max_u_abs", max(abs(res_main.u)), ...
            "validation_ok", valid_ok, ...
            "rmse_med", rmse_med, ...
            "max_err", max_err ...
        );
    end

    suite = struct("tag", tag_impl, "n_pts_modelo", N_PTS_MODELO, "dados", dados);
endfunction

function tol = reg_numeric_tol(field_name, ref_val, cur_val)
    scale = max([1d0; abs(ref_val); abs(cur_val)]);
    select field_name
    case "rmse_med" then
        tol = max(1d-14, 1d-12 * scale);
    case "max_err" then
        tol = max(1d-14, 1d-12 * scale);
    else
        tol = 1d-12 * scale;
    end
endfunction

reg_ensure_dir(outputs_dir);

if ~isfile(baseline_file) then
    error("Baseline monolitico nao encontrado: " + baseline_file);
end
exec(baseline_file, -1);
baseline_suite = reg_coletar_suite("monolitico_frozen");

for i = 1:size(module_files, "*")
    module_file = fullpath(fullfile(src_dir, module_files(i)));
    if ~isfile(module_file) then
        error("Modulo nao encontrado: " + module_file);
    end
    exec(module_file, -1);
end
modular_suite = reg_coletar_suite("modular_atual");

numeric_fields = ["C"; "P"; "Delta"; "sigma_max"; "x_max"; "max_theta_abs"; "max_w_abs"; "max_u_abs"; "rmse_med"; "max_err"];
display_fields = ["C"; "P"; "Delta"; "sigma_max"; "x_max"; "max|theta|"; "max|w|"; "max|u|"; "RMSE medio"; "MaxErr"];

max_diffs = -ones(size(numeric_fields, "*"), 1);
max_diff_esq = zeros(size(numeric_fields, "*"), 1);
max_diff_tols = zeros(size(numeric_fields, "*"), 1);
global_pass = %t;
global_max_diff = -1d0;
global_max_field = "";
global_max_esq = 0;
global_max_tol = 0.0;

report_lines = [ ...
    "REGRESSAO NUMERICA - MONOLITICO VS MODULAR"; ...
    "Timestamp: " + reg_timestamp(); ...
    "Projeto: " + project_root; ...
    "Baseline congelado: " + baseline_file; ...
    "Modulos atuais:" ...
];
for i = 1:size(module_files, "*")
    report_lines($+1) = "  - " + fullpath(fullfile(src_dir, module_files(i)));
end
report_lines($+1) = "Campos verificados por esquema:";
report_lines($+1) = "  - Caso principal: C, P, Delta, sigma_max, x_max, max|theta|, max|w|, max|u|";
report_lines($+1) = "  - Caso de validacao: status global de comparar_com_paper, RMSE medio e MaxErr";
report_lines($+1) = "Criterios de equivalencia:";
report_lines($+1) = "  - status global da validacao: igualdade estrita";
report_lines($+1) = "  - C, P, Delta, sigma_max, x_max, max|theta|, max|w|, max|u|:";
report_lines($+1) = "    |delta| <= 1d-12 * max(1, |baseline|, |modular|)";
report_lines($+1) = "  - RMSE medio e MaxErr:";
report_lines($+1) = "    |delta| <= max(1d-14, 1d-12 * max(1, |baseline|, |modular|))";
report_lines($+1) = "Resultados por esquema:";

csv_lines = "scheme,name,C_diff,P_diff,Delta_diff,sigma_max_diff,x_max_diff,max_theta_diff,max_w_diff,max_u_diff,rmse_med_diff,max_err_diff,validation_ok_baseline,validation_ok_modular,validation_ok_match,scheme_status";

for esq = 1:6
    key = "e" + string(esq);
    base = baseline_suite.dados(key);
    modl = modular_suite.dados(key);
    scheme_pass = %t;
    scheme_max_diff = -1d0;
    scheme_max_field = "";

    csv_line = string(esq) + "," + base.nome;

    for i = 1:size(numeric_fields, "*")
        field_name = numeric_fields(i);
        diff_abs = abs(modl(field_name) - base(field_name));
        tol = reg_numeric_tol(field_name, base(field_name), modl(field_name));
        if diff_abs > tol then
            scheme_pass = %f;
            global_pass = %f;
        end
        if diff_abs > max_diffs(i) then
            max_diffs(i) = diff_abs;
            max_diff_esq(i) = esq;
            max_diff_tols(i) = tol;
        end
        if diff_abs > global_max_diff then
            global_max_diff = diff_abs;
            global_max_field = display_fields(i);
            global_max_esq = esq;
            global_max_tol = tol;
        end
        if diff_abs > scheme_max_diff then
            scheme_max_diff = diff_abs;
            scheme_max_field = display_fields(i);
        end
        csv_line = csv_line + msprintf(",%0.16e", diff_abs);
    end

    valid_match = (base.validation_ok == modl.validation_ok);
    if ~valid_match then
        scheme_pass = %f;
        global_pass = %f;
    end

    csv_line = csv_line + "," + reg_bool01(base.validation_ok) + "," + reg_bool01(modl.validation_ok) + "," + reg_bool01(valid_match) + "," + reg_bool(scheme_pass);
    csv_lines($+1) = csv_line;

    report_lines($+1) = msprintf("  - Esq %d (%s): %s  |  maior diff=%0.16e em %s", esq, base.nome, reg_bool(scheme_pass), max(scheme_max_diff, 0.0), scheme_max_field);
    if ~valid_match then
        report_lines($+1) = msprintf("    Observacao: status global da validacao divergiu (baseline=%s, modular=%s)", reg_bool(base.validation_ok), reg_bool(modl.validation_ok));
    end
end

for i = 1:size(numeric_fields, "*")
    if max_diff_esq(i) == 0 then
        max_diff_esq(i) = 1;
        max_diffs(i) = 0.0;
        max_diff_tols(i) = reg_numeric_tol(numeric_fields(i), baseline_suite.dados("e1")(numeric_fields(i)), modular_suite.dados("e1")(numeric_fields(i)));
    end
end

report_lines($+1) = "Maior diferenca numerica por campo:";
for i = 1:size(numeric_fields, "*")
    report_lines($+1) = msprintf("  - %-12s diff_max=%0.16e  esq=%d  tol=%0.16e", display_fields(i), max_diffs(i), max_diff_esq(i), max_diff_tols(i));
end
report_lines($+1) = msprintf("Maior diferenca global: campo=%s  esq=%d  diff=%0.16e  tol=%0.16e", global_max_field, global_max_esq, max(global_max_diff, 0.0), global_max_tol);
report_lines($+1) = "Resultado final: " + reg_bool(global_pass);
report_lines($+1) = "Relatorio salvo em: " + report_path;
report_lines($+1) = "Resumo CSV salvo em: " + csv_path;

mputl(report_lines, report_path);
mputl(csv_lines, csv_path);

mprintf("==============================================================\n");
mprintf("  REGRESSAO MONOLITICO VS MODULAR\n");
mprintf("==============================================================\n");
mprintf("  Baseline: %s\n", baseline_file);
mprintf("  Relatorio: %s\n", report_path);
mprintf("  CSV: %s\n", csv_path);
mprintf("  Resultado final: %s\n", reg_bool(global_pass));
mprintf("  Maior diferenca numerica: %0.16e  [%s, Esq %d]\n", max(global_max_diff, 0.0), global_max_field, global_max_esq);
mprintf("==============================================================\n");
