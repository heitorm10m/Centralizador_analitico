// ----------------------------------------------------------------------
// NUCLEO MECANICO
// ----------------------------------------------------------------------
function [nome, tipo, axial, cnum, desc] = get_esquema_meta(esq)
    validar_esquema_id(esq);
    nome  = ESQ_NOME(esq);
    tipo  = ESQ_TIPO(esq);
    axial = ESQ_AXIAL(esq);
    cnum  = ESQ_CNUM(esq);
    desc  = ESQ_DESC(esq);
endfunction

// ----------------------------------------------------------------------
// CAMPO ANALITICO N(x), Q(x), M(x)
// ----------------------------------------------------------------------
function [x, N, Q, M] = campo_esquema(esq, P, l, f, n_pts)
    if argn(2) < 5 then
        n_pts = [];
    end
    validar_esquema_id(esq);
    validar_escalar_finito(P, "P");
    validar_escalar_positivo(l, "l");
    validar_escalar_positivo(f, "f");
    n_pts = normalizar_n_pts(n_pts);

    x  = linspace(-l, l, n_pts)';
    H  = heaviside_local(x);
    xi = (x + l) / l;
    xH = (x / l) .* H;

    select esq
    case 1 then
        N = -P * f / l * ones(x);
        Q = P * (0.5 - H);
        M = P * l * (0.5 * xi - xH);
    case 2 then
        N = -(25/64) * P * f / l * ones(x);
        Q = P * (-9/32 + (25/32) * xi - H);
        M = P * l * (-(9/32) * xi + (25/64) * xi.^2 - xH);
    case 3 then
        N = -(5/8) * P * f / l * ones(x);
        Q = P * (11/16 - H);
        M = P * l * (-3/8 + (11/16) * xi - xH);
    case 4 then
        N = -(5/12) * P * f / l * ones(x);
        Q = P * (-17/48 + (5/6) * xi - H);
        M = P * l * (1/24 - (17/48) * xi + (5/12) * xi.^2 - xH);
    case 5 then
        N = -P * f / l * ones(x);
        Q = P * (0.5 - H);
        M = P * l * (-1/4 + 0.5 * xi - xH);
    case 6 then
        N = -(15/32) * P * f / l * ones(x);
        Q = P * (-7/16 + (15/16) * xi - H);
        M = P * l * (1/16 - (7/16) * xi + (15/32) * xi.^2 - xH);
    else
        error(msprintf("Esquema %d invalido. Use 1 a 6.", esq));
    end
endfunction

// ----------------------------------------------------------------------
// FUNCAO PRINCIPAL DE CALCULO
// ----------------------------------------------------------------------
function res = compute_centralizer(esq, E, b, h, l, f, sigma_adm, tipo_entrada, valor_entrada, n_pts)
    if argn(2) < 10 then
        n_pts = [];
    end
    validar_esquema_id(esq);
    validar_escalar_positivo(E, "E");
    validar_escalar_positivo(b, "b");
    validar_escalar_positivo(h, "h");
    validar_escalar_positivo(l, "l");
    validar_escalar_positivo(f, "f");
    validar_escalar_positivo(sigma_adm, "sigma_adm");
    validar_tipo_entrada(tipo_entrada);
    validar_escalar_finito(valor_entrada, "valor_entrada");
    n_pts = normalizar_n_pts(n_pts);

    J   = b * h^3 / 12.0;
    F_s = b * h;
    EJ  = E * J;
    if J <= 0 | isnan(J) | abs(J) == %inf then
        error("J invalido");
    end
    if F_s <= 0 | isnan(F_s) | abs(F_s) == %inf then
        error("F_s invalido");
    end
    if EJ <= 0 | isnan(EJ) | abs(EJ) == %inf then
        error("EJ invalido");
    end

    [nome, tipo, axial, C_num, desc] = get_esquema_meta(esq);
    C = C_num * EJ / l^3;
    if C <= 0 | isnan(C) | abs(C) == %inf then
        error("C invalido");
    end

    // Convencao algebrica: Delta e P podem ser positivos ou negativos; o sinal segue a entrada do modelo.
    if tipo_entrada == "deslocamento" then
        Delta = valor_entrada;
        P = C * Delta;
    elseif tipo_entrada == "forca" then
        P = valor_entrada;
        Delta = P / C;
    else
        error("tipo_entrada deve ser deslocamento ou forca");
    end

    [x, N_x, Q_x, M_x] = campo_esquema(esq, P, l, f, n_pts);
    kin = campo_cinematico(esq, x, M_x, P, l, f, E, J);

    theta_x = kin.theta;
    w_x     = kin.w;
    u_x     = kin.u;

    s_axial  = N_x / F_s;
    s_bend   = M_x * (h / 2) / J;
    s_sup    = s_axial + s_bend;
    s_inf    = s_axial - s_bend;
    sigma_eq = max(abs(s_sup), abs(s_inf));
    validar_real_finito(sigma_eq, "sigma_eq");

    [sigma_max, idx_max] = max(sigma_eq);
    x_max = x(idx_max);

    if sigma_max > 1d-12 then
        CS        = sigma_adm / sigma_max;
        P_adm     = P * CS;
        Delta_adm = P_adm / C;
    else
        CS        = %inf;
        P_adm     = %inf;
        Delta_adm = %inf;
    end

    // ===========================================================
    // BLOCO 7 - HIPOTESES DO MODELO, CRITERIOS INTERNOS E CRITERIO NOMINAL
    // Este bloco separa:
    //   - hipoteses analiticas do modelo: (f/l)^2 << 1, h/R << 1 e max|theta| << 1
    //   - criterios operacionais internos do software: 0.0625, 0.10 e 0.175 rad
    //   - restricao geometrica fisica: |Delta| < f
    //   - criterio resistente nominal: sigma_max <= sigma_adm pela Eq.(22)
    // Observacao: estabilidade tangente, snap-through e ponto-limite estao
    // fora do escopo deste script.
    // ===========================================================
    eps_s     = (f / l)^2;           // parametro assintotico de arco raso
    eps_c     = h / kin.R;           // curvatura relativa da viga curva
    eta_theta = max(abs(theta_x));   // rotacao maxima no arco
    eta_Delta = abs(Delta) / f;      // convergencia relativa (indicador fisico)
    sv        = sigma_max / sigma_adm;

    checks = struct();
    checks.arco_raso = struct("valor", eps_s, "limite", 0.0625, "ok", eps_s < 0.0625, ..
        "desc", "(f/l)^2 < 0.0625  (criterio interno de arco raso)", ..
        "formula", "Hipotese do modelo: (f/l)^2 << 1  [referencia analitica]");
    checks.curvatura_relativa = struct("valor", eps_c, "limite", 0.10, "ok", eps_c < 0.10, ..
        "desc", "h/R < 0.10  (criterio interno de viga curva delgada)", ..
        "formula", "Hipotese do modelo: h/R << 1  [viga curva delgada]");
    checks.rotacao_max = struct("valor", eta_theta, "limite", 0.175, "ok", eta_theta < 0.175, ..
        "desc", "max|theta| < 0.175 rad  (criterio interno de pequenas rotacoes)", ..
        "formula", "Hipotese do modelo: max|theta| << 1  [avaliacao cinematica]");
    checks.limite_fisico = struct("valor", eta_Delta, "limite", 1.00, "ok", eta_Delta < 1.00, ..
        "desc", "|Delta|/f < 1.00  (restricao geometrica fisica)", ..
        "formula", "Restricao fisica: |Delta| < f  [nao define linearidade por si so]");
    checks.resistencia = struct("valor", sv, "limite", 1.00, "ok", sv <= 1.00, ..
        "desc", "sigma_max <= sigma_adm  (criterio resistente nominal)", ..
        "formula", "Criterio nominal: sigma_eq <= [sigma]  [Eq.(22)]");

    n_viol = 0;
    cfields = fieldnames(checks);
    for i = 1:size(cfields, "*")
        if ~checks(cfields(i)).ok then
            n_viol = n_viol + 1;
        end
    end

    if n_viol == 0 then
        regime = "DENTRO DOS CRITERIOS INTERNOS - hipoteses operacionais e criterio nominal sem violacoes";
    elseif ~checks.rotacao_max.ok then
        regime = "ATENCAO - criterio interno de pequenas rotacoes violado; estabilidade nao linear nao e verificada";
    elseif ~checks.resistencia.ok then
        regime = "FALHA ESTRUTURAL NOMINAL - sigma_max > sigma_adm";
    elseif ~checks.curvatura_relativa.ok & (n_viol == 1) then
        regime = "ATENCAO - criterio interno h/R violado; considerar modelo de viga curva mais completo ou MEF";
    elseif ~checks.arco_raso.ok & (n_viol == 1) then
        regime = "ATENCAO - criterio interno de arco raso violado; resultado estimativo";
    else
        regime = msprintf("FORA DO DOMINIO OPERACIONAL - %d verificacao(oes) nao atendida(s)", n_viol);
    end

    res = struct( ...
        "esq", esq, "nome", nome, "tipo", tipo, "axial", axial, ...
        "E", E, "b", b, "h", h, "l", l, "f", f, "sigma_adm", sigma_adm, ...
        "J", J, "F_s", F_s, "EJ", EJ, ...
        "C_num", C_num, "C", C, ...
        "P", P, "Delta", Delta, "P_adm", P_adm, "Delta_adm", Delta_adm, "CS", CS, "n_pts", n_pts, ...
        "x", x, "N", N_x, "Q", Q_x, "M", M_x, ...
        "s_axial", s_axial, "s_bend", s_bend, "s_sup", s_sup, "s_inf", s_inf, ...
        "sigma_eq", sigma_eq, "sigma_max", sigma_max, "x_max", x_max, ...
        "theta", theta_x, "w", w_x, "u", u_x, ...
        "R", kin.R, "alpha", kin.alpha, "c1", kin.c1, "c2", kin.c2, "c3", kin.c3, ...
        "lin_res_abs", kin.lin_res_abs, "lin_res_rel", kin.lin_res_rel, ...
        "rankA", kin.rankA, "rcondA", kin.rcondA, "detA", kin.detA, ...
        "bc_res", kin.bc_res, ...
        "checks", checks, "n_viol", n_viol, "regime", regime ...
    );
endfunction
