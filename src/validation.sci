// ----------------------------------------------------------------------
// FUNCOES DE AMOSTRAGEM, REFERENCIAS E VALIDACAO
// ----------------------------------------------------------------------
function pts = _amostrar_campo_normalizado(x, y, l_ref, xeval, ndigits)
    if argn(2) < 4 then
        xeval = [-1.0;-0.75;-0.5;-0.25;0.0;0.25;0.5;0.75;1.0];
    end
    if argn(2) < 5 then
        ndigits = 5;
    end
    validar_real_finito(x, "x");
    validar_real_finito(y, "y");
    validar_real_finito(xeval, "xeval");
    validar_escalar_positivo(l_ref, "l_ref");
    validar_escalar_finito(ndigits, "ndigits");
    if size(x, "*") <> size(y, "*") then
        error("x e y devem ter mesmo tamanho");
    end

    npts = size(xeval, "*");
    pts  = zeros(npts, 2);
    xbar = x / l_ref;
    scale = 10^ndigits;
    for i = 1:npts
        [mval, idx] = min(abs(xbar - xeval(i)));
        pts(i,1) = xeval(i);
        pts(i,2) = round(y(idx) * scale) / scale;
    end
endfunction

function res = sample_on_pairs(x, y, l_ref, xeval)
    res = _amostrar_campo_normalizado(x, y, l_ref, xeval, 5);
endfunction

function ref = _gerar_sigfp_referencia(esq, l_ref, f_ref, h_ref, b_ref, E_ref, Delta_ref, n_ref)
    if argn(2) < 2 then l_ref = 0.150; end
    if argn(2) < 3 then f_ref = 0.1 * l_ref; end
    if argn(2) < 4 then h_ref = 0.024 * l_ref; end
    if argn(2) < 5 then b_ref = 0.030; end
    if argn(2) < 6 then E_ref = 210d9; end
    if argn(2) < 7 then Delta_ref = 0.002; end
    if argn(2) < 8 then n_ref = []; end
    n_ref = normalizar_n_pts(n_ref);

    res_ref = compute_centralizer(esq, E_ref, b_ref, h_ref, l_ref, f_ref, 300d6, "deslocamento", Delta_ref, n_ref);
    [x_r, N_r, Q_r, M_r] = campo_esquema(esq, res_ref.P, l_ref, f_ref, n_ref);
    s_axial_r = N_r / res_ref.F_s;
    s_bend_r  = M_r * (h_ref / 2) / res_ref.J;
    sig_eq_r  = max(abs(s_axial_r + s_bend_r), abs(s_axial_r - s_bend_r));
    sig_fp    = sig_eq_r * res_ref.F_s / res_ref.P;
    ref       = _amostrar_campo_normalizado(x_r, sig_fp, l_ref);
endfunction

function _gerar_pontos_cinematicos(l_ref, f_ref, h_ref, b_ref, E_ref, n_ref)
    global PONTOS_PAPER;
    if argn(2) < 1 then l_ref = 0.150; end
    if argn(2) < 2 then f_ref = 0.1 * l_ref; end
    if argn(2) < 3 then h_ref = 0.024 * l_ref; end
    if argn(2) < 4 then b_ref = 0.030; end
    if argn(2) < 5 then E_ref = 210d9; end
    if argn(2) < 6 then n_ref = []; end
    n_ref = normalizar_n_pts(n_ref);

    J_ref = b_ref * h_ref^3 / 12;
    for esq = 1:6
        [x_r, N_r, Q_r, M_r] = campo_esquema(esq, 1.0, l_ref, f_ref, n_ref);
        kin_r = campo_cinematico(esq, x_r, M_r, 1.0, l_ref, f_ref, E_ref, J_ref);
        EJ_r  = E_ref * J_ref;

        th_bar = EJ_r * kin_r.theta / (l_ref^2);
        w_bar  = EJ_r * kin_r.w     / (l_ref^3);
        u_bar  = EJ_r * kin_r.u     / (l_ref^3);

        key = "e" + string(esq);
        PONTOS_PAPER(key).th = _amostrar_campo_normalizado(x_r, th_bar, l_ref);
        PONTOS_PAPER(key).w  = _amostrar_campo_normalizado(x_r, w_bar,  l_ref);
        PONTOS_PAPER(key).u  = _amostrar_campo_normalizado(x_r, u_bar,  l_ref);
    end
endfunction

function tol = get_tol(grandeza)
    global TOL_POR_CAMPO;
    fn = fieldnames(TOL_POR_CAMPO);
    if or(fn == grandeza) then
        tol = TOL_POR_CAMPO(grandeza);
    else
        tol = TOL_POR_CAMPO("_static");
    end
endfunction

// ----------------------------------------------------------------------
// VALIDACAO EXTERNA DOS CAMPOS E REGRESSAO INTERNA DA RECONSTRUCAO
// ----------------------------------------------------------------------
function resultados = comparar_com_paper(res, verbose, n_pts_validacao)
    global PONTOS_PAPER;
    if argn(2) < 2 then verbose = %t; end
    if argn(2) < 3 then n_pts_validacao = []; end
    n_pts_validacao = normalizar_n_pts(n_pts_validacao);

    [x_fine, N_f, Q_f, M_f] = campo_esquema(res.esq, res.P, res.l, res.f, n_pts_validacao);
    kin_f = campo_cinematico(res.esq, x_fine, M_f, res.P, res.l, res.f, res.E, res.J);

    res_val = res;
    res_val.x = x_fine;
    res_val.N = N_f;
    res_val.Q = Q_f;
    res_val.M = M_f;
    res_val.theta = kin_f.theta;
    res_val.w     = kin_f.w;
    res_val.u     = kin_f.u;
    s_axial_f = N_f / res.F_s;
    s_bend_f  = M_f * (res.h / 2) / res.J;
    res_val.sigma_eq = max(abs(s_axial_f + s_bend_f), abs(s_axial_f - s_bend_f));
    res = res_val;

    key = "e" + string(res.esq);
    if ~or(fieldnames(PONTOS_PAPER) == key) then
        error("Pontos de referencia nao cadastrados para o esquema " + string(res.esq));
    end

    campos_calc = struct( ...
        "N_P",    res.N / res.P, ...
        "Q_P",    res.Q / res.P, ...
        "M_Pl",   res.M / (res.P * res.l), ...
        "sig_FP", res.sigma_eq * res.F_s / res.P, ...
        "th",     res.EJ * res.theta / (res.P * res.l^2), ...
        "w",      res.EJ * res.w     / (res.P * res.l^3), ...
        "u",      res.EJ * res.u     / (res.P * res.l^3) ...
    );

    grandezas = ["N_P"; "Q_P"; "M_Pl"; "sig_FP"; "th"; "w"; "u"];
    resultados = struct();

    if verbose then
        mprintf("\n==========================================================\n");
        mprintf("  VALIDACAO QUANTITATIVA - Esq %d: %s\n", res.esq, res.nome);
        mprintf("  Referencia externa: Eqs.(10)-(20), Eq.(22), f/l=%0.3f  h/l=%0.4f\n", res.f/res.l, res.h/res.l);
        mprintf("  Regressao interna: campo_cinematico em malha fina (n=%d)\n", n_pts_validacao);
        mprintf("==========================================================\n");
    end

    for ig = 1:size(grandezas, "*")
        grandeza = grandezas(ig);
        pontos_ref = PONTOS_PAPER(key)(grandeza);
        y_calc_full = campos_calc(grandeza);
        yi_refs_all = pontos_ref(:,2);

        if grandeza == "sig_FP" then
            norm_ref = max(max(abs(yi_refs_all)), 1d-6);
        else
            norm_ref = 1.0;
        end

        npr = size(pontos_ref, 1);
        erros = zeros(npr,1);
        for i = 1:npr
            xi_ref = pontos_ref(i,1);
            yi_ref = pontos_ref(i,2);
            xi_abs = xi_ref * res.l;
            idx = sum(res.x < xi_abs) + 1;
            idx = clip_scalar(idx, 2, size(res.x, "*"));
            x0 = res.x(idx-1); x1 = res.x(idx);
            y0 = y_calc_full(idx-1); y1 = y_calc_full(idx);
            if abs(x1 - x0) > 1d-15 then
                yi_calc = y0 + (y1 - y0) * (xi_abs - x0) / (x1 - x0);
            else
                yi_calc = y0;
            end
            erros(i) = abs(yi_calc - yi_ref) / norm_ref;
        end

        rmse    = sqrt(mean(erros.^2));
        max_err = max(erros);
        tol     = get_tol(grandeza);
        aprovado = (rmse < tol.rmse) & (max_err < tol.max);

        if aprovado then
            status = "APROVADO";
        elseif rmse < tol.rmse * 10 then
            status = "PROXIMO_DO_LIMIAR";
        else
            status = "REPROVADO";
        end

        resultados(grandeza) = struct("rmse", rmse, "max_err", max_err, "n_pts", npr, "status", status);

        if verbose then
            mprintf("  %-8s  RMSE=%0.4e  MaxErr=%0.4e  n=%2d  %s\n", grandeza, rmse, max_err, npr, status);
        end
    end

    if verbose then
        global_rmse = 0.0;
        global_max  = 0.0;
        global_ok   = %t;
        for ig = 1:size(grandezas, "*")
            r = resultados(grandezas(ig));
            global_rmse = global_rmse + r.rmse;
            global_max  = max(global_max, r.max_err);
            global_ok   = global_ok & (r.status == "APROVADO");
        end
        global_rmse = global_rmse / size(grandezas, "*");
        mprintf("----------------------------------------------------------\n");
        mprintf("  RMSE medio = %0.2e   MaxErr = %0.2e\n", global_rmse, global_max);
        mprintf("  Tolerancias (ver TOL_POR_CAMPO):\n");
        mprintf("    N,Q,M  : RMSE<5e-4 abs, Max<1e-3 abs  [validacao externa analitica]\n");
        mprintf("    sig_FP : RMSE<5e-4 rel                 [validacao externa nominal]\n");
        mprintf("    th,w,u : RMSE<5e-3 abs                 [regressao interna cinematica]\n");
        mprintf("  Escopo: comparacao de campos e regressao cinematica; estabilidade tangente,\n");
        mprintf("          snap-through e ponto-limite estao fora do escopo.\n");
        if global_ok then
            mprintf("  Diagnostico: APROVADO NOS LIMIARES CONFIGURADOS\n");
        else
            mprintf("  Diagnostico: REPROVADO NOS LIMIARES CONFIGURADOS\n");
        end
        mprintf("==========================================================\n");
    end
endfunction
