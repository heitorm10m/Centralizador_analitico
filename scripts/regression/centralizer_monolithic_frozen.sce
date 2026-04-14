// ----------------------------------------------------------------------
// BASELINE MONOLITICO CONGELADO PARA REGRESSAO
// ----------------------------------------------------------------------
// Reconstruido a partir da ultima versao monolitica que permaneceu em NO_DIFF
// em relacao ao projeto modularizado. Este arquivo existe apenas para
// regressao numerica auditavel e nao participa da execucao normal.

global ESQ_NOME ESQ_TIPO ESQ_AXIAL ESQ_CNUM ESQ_DESC;
global PONTOS_PAPER TOL_POR_CAMPO MAIN_DIR PROJECT_ROOT OUTPUT_DIR OUTPUT_IMAGES_DIR N_PTS_DEFAULT;

MAIN_DIR = get_absolute_file_path();
PROJECT_ROOT = fullpath(fullfile(MAIN_DIR, "..", ".."));
OUTPUT_DIR = fullpath(fullfile(PROJECT_ROOT, "outputs"));
OUTPUT_IMAGES_DIR = fullpath(fullfile(OUTPUT_DIR, "images"));
N_PTS_DEFAULT = 8001;

ESQ_NOME  = ["Articulado Movel"; "Articulado Fixo"; "Fundido Movel"; ..
             "Fundido Fixo"; "Soldado Movel"; "Soldado Fixo"];
ESQ_TIPO  = ["articulado"; "articulado"; "fundido"; "fundido"; "soldado"; "soldado"];
ESQ_AXIAL = ["livre"; "fixo"; "livre"; "fixo"; "livre"; "fixo"];
ESQ_CNUM  = [6; 256; 96/7; 288; 24; 384];
ESQ_DESC  = ["SS-livre"; "SS-fixo"; "PC-livre"; "PC-fixo"; "CC-livre"; "CC-fixo"];

function init_pontos_paper(n_ref)
    global PONTOS_PAPER;
    l_ref = 0.150;
    f_ref = 0.1 * l_ref;
    h_ref = 0.024 * l_ref;
    b_ref = 0.030;
    E_ref = 210d9;
    Delta_ref = 0.002;
    if argn(2) < 1 then n_ref = []; end
    n_ref = normalizar_n_pts(n_ref);

    PONTOS_PAPER = struct();
    for esq = 1:6
        key = "e" + string(esq);
        [x_r, N_r, Q_r, M_r] = campo_esquema(esq, 1.0, l_ref, f_ref, n_ref);
        PONTOS_PAPER(key) = struct( ...
            "N_P",   _amostrar_campo_normalizado(x_r, N_r, l_ref), ...
            "Q_P",   _amostrar_campo_normalizado(x_r, Q_r, l_ref), ...
            "M_Pl",  _amostrar_campo_normalizado(x_r, M_r / l_ref, l_ref), ...
            "sig_FP", _gerar_sigfp_referencia(esq, l_ref, f_ref, h_ref, b_ref, E_ref, Delta_ref, n_ref) ...
        );
    end
    _gerar_pontos_cinematicos(l_ref, f_ref, h_ref, b_ref, E_ref, n_ref);
endfunction

function init_tolerancias()
    global TOL_POR_CAMPO;
    TOL_POR_CAMPO = struct( ...
        "_static", struct("rmse", 5d-4, "max", 1d-3), ...
        "N_P",     struct("rmse", 5d-4, "max", 1d-3), ...
        "Q_P",     struct("rmse", 5d-4, "max", 1d-3), ...
        "M_Pl",    struct("rmse", 5d-4, "max", 1d-3), ...
        "sig_FP",  struct("rmse", 5d-4, "max", 1d-3), ...
        "th",      struct("rmse", 5d-3, "max", 1d-2), ...
        "w",       struct("rmse", 5d-3, "max", 1d-2), ...
        "u",       struct("rmse", 5d-3, "max", 1d-2) ...
    );
endfunction

// ----------------------------------------------------------------------
// UTILITARIOS GENERICOS
// ----------------------------------------------------------------------
function H = heaviside_local(x)
    H = zeros(x);
    H(find(x > 0)) = 1;
    idx0 = find(abs(x) < 1d-14);
    if idx0 <> [] then
        H(idx0) = 0.5;
    end
endfunction

function out = cumtrapz_local(y, x)
    n = size(y, "*");
    out = zeros(y);
    if n <= 1 then
        return;
    end
    for i = 2:n
        out(i) = out(i-1) + 0.5 * (y(i) + y(i-1)) * (x(i) - x(i-1));
    end
endfunction

function s = maxabs(v)
    s = max(abs(v));
endfunction

function val = clip_scalar(v, vmin, vmax)
    val = min(max(v, vmin), vmax);
endfunction

function validar_real_finito(v, nome)
    if type(v) <> 1 then
        error(nome + " deve ser real");
    end
    if ~isreal(v) then
        error(nome + " deve ser real");
    end
    if or(isnan(v)) | or(abs(v) == %inf) then
        error(nome + " deve ser finito");
    end
endfunction

function validar_escalar_finito(v, nome)
    if size(v, "*") <> 1 then
        error(nome + " deve ser escalar");
    end
    validar_real_finito(v, nome);
endfunction

function validar_escalar_positivo(v, nome)
    validar_escalar_finito(v, nome);
    if v <= 0 then
        error(nome + " deve ser positivo");
    end
endfunction

function validar_esquema_id(esq)
    validar_escalar_finito(esq, "esq");
    if abs(esq - round(esq)) > 1d-12 then
        error("esq deve ser inteiro");
    end
    if esq < 1 | esq > 6 then
        error("esq deve estar entre 1 e 6");
    end
endfunction

function validar_tipo_entrada(tipo_entrada)
    if type(tipo_entrada) <> 10 | size(tipo_entrada, "*") <> 1 then
        error("tipo_entrada deve ser string");
    end
    if tipo_entrada <> "deslocamento" & tipo_entrada <> "forca" then
        error("tipo_entrada deve ser deslocamento ou forca");
    end
endfunction

function s = bool_str(flag)
    if flag then
        s = "OK";
    else
        s = "FALHA";
    end
endfunction

function s = pad_right(str, n)
    s = str;
    while length(s) < n
        s = s + " ";
    end
endfunction

function n_pts = normalizar_n_pts(n_pts)
    global N_PTS_DEFAULT;
    if argn(2) < 1 then
        n_pts = N_PTS_DEFAULT;
    elseif size(n_pts, "*") == 0 then
        n_pts = N_PTS_DEFAULT;
    end
    validar_escalar_finito(n_pts, "n_pts");
    if abs(n_pts - round(n_pts)) > 1d-12 then
        error("n_pts deve ser inteiro");
    end
    n_pts = round(n_pts);
    if n_pts < 3 then
        error("n_pts deve ser maior ou igual a 3");
    end
    // Malha impar garante que x=0 esteja presente e que a Heaviside seja avaliada no ponto medio.
    if floor(n_pts / 2) == n_pts / 2 then
        n_pts = n_pts + 1;
    end
endfunction

function garantir_diretorio(path_dir)
    if ~isdir(path_dir) then
        mkdir(path_dir);
    end
endfunction

function caminho = caminho_saida_arquivo(nome_arquivo)
    global OUTPUT_DIR OUTPUT_IMAGES_DIR;
    garantir_diretorio(OUTPUT_DIR);
    garantir_diretorio(OUTPUT_IMAGES_DIR);
    caminho = fullfile(OUTPUT_IMAGES_DIR, nome_arquivo);
endfunction

function salvar_figura_png(nome_arquivo)
    caminho_png = caminho_saida_arquivo(nome_arquivo);
    xs2png(gcf(), caminho_png);
    mprintf("Figura salva como %s\n", caminho_png);
endfunction

// ----------------------------------------------------------------------
// CAMPOS CINEMATICOS theta(x), w(x), u(x)
// ----------------------------------------------------------------------
function validar_struct_finito(st, nome)
    fn = fieldnames(st);
    for i = 1:size(fn, "*")
        validar_real_finito(st(fn(i)), nome + "." + fn(i));
    end
endfunction

function info = diagnosticar_sistema_linear(A)
    n = min(size(A, 1), size(A, 2));
    rankA = %nan;
    rcondA = %nan;
    detA = %nan;
    quase_singular = %f;

    if exists("rank") == 1 then
        rankA = rank(A);
        if rankA < n then
            quase_singular = %t;
        end
    end

    if exists("rcond") == 1 then
        rcondA = rcond(A);
        if isnan(rcondA) | rcondA <= 1d-12 then
            quase_singular = %t;
        end
    elseif exists("det") == 1 & exists("norm") == 1 then
        detA = det(A);
        escalaA = max(norm(A, 1), 1d0)^n;
        if abs(detA) <= 1d-12 * escalaA then
            quase_singular = %t;
        end
    end

    info = struct("rankA", rankA, "rcondA", rcondA, "detA", detA, "quase_singular", quase_singular);
endfunction

function bc = bc_struct(theta, w, u, alpha)
    n  = size(theta, "*");
    iL = 1;
    iR = n;
    iM = floor(n/2) + 1;
    bc = struct( ...
        "uxL", u(iL) - alpha*w(iL), ...
        "uyL", w(iL) + alpha*u(iL), ...
        "thL", theta(iL), ...
        "uxR", u(iR) + alpha*w(iR), ...
        "uyR", w(iR) - alpha*u(iR), ...
        "thR", theta(iR), ...
        "dux", (u(iR)+alpha*w(iR)) - (u(iL)-alpha*w(iL)), ...
        "thM", theta(iM) ...
    );
endfunction

function val = bc_get(bc, name)
    select name
    case "uxL" then val = bc.uxL;
    case "uyL" then val = bc.uyL;
    case "thL" then val = bc.thL;
    case "uxR" then val = bc.uxR;
    case "uyR" then val = bc.uyR;
    case "thR" then val = bc.thR;
    case "dux" then val = bc.dux;
    case "thM" then val = bc.thM;
    else
        error("Nome de BC nao reconhecido: " + name);
    end
endfunction

function [theta, w, u] = fields_local(c1, c2, c3, I1, I2, I3, s, R)
    theta = c1 + I1;
    w     = c2 + c1*s + I2;
    u     = c3 - (c2*s + 0.5*c1*s.^2 + I3) / R;
endfunction

function kin = campo_cinematico(esq, x, M, P, l, f, E, J)
    validar_esquema_id(esq);
    validar_real_finito(x, "x");
    validar_real_finito(M, "M");
    if size(x, "*") <> size(M, "*") then
        error("x e M devem ter mesmo tamanho");
    end
    if size(x, "*") < 3 then
        error("x deve ter ao menos 3 pontos");
    end
    validar_escalar_finito(P, "P");
    validar_escalar_positivo(l, "l");
    validar_escalar_positivo(f, "f");
    validar_escalar_positivo(E, "E");
    validar_escalar_positivo(J, "J");

    EJ    = E * J;
    R     = l^2 / (2.0 * f);
    alpha = 2.0 * f / l;
    s     = x + l;

    if EJ <= 0 | isnan(EJ) | abs(EJ) == %inf then
        error("EJ invalido");
    end
    if R <= 0 | isnan(R) | abs(R) == %inf then
        error("R invalido");
    end
    if isnan(alpha) | abs(alpha) == %inf then
        error("alpha invalido");
    end

    I1 = cumtrapz_local(M / EJ, x);
    I2 = cumtrapz_local(I1, x);
    I3 = cumtrapz_local(I2, x);

    [th0, w0, u0] = fields_local(0.0, 0.0, 0.0, I1, I2, I3, s, R);
    bc0 = bc_struct(th0, w0, u0, alpha);

    // Cada esquema fecha a reconstrucao cinematica com 3 BCs independentes.
    // Esse fechamento pertence ao modelo interno e nao constitui validacao externa.
    bc_triplets = list( ...
        ["uyL" "uyR" "uxL"], ...
        ["uyL" "uyR" "thM"], ...
        ["uyL" "uxL" "thL"], ...
        ["uyL" "uxL" "thL"], ...
        ["uyL" "uyR" "thL"], ...
        ["uyL" "uyR" "thL"] ...
    );

    chosen = bc_triplets(esq);
    bc_desc = chosen(1) + "," + chosen(2) + "," + chosen(3);
    A = zeros(3,3);
    bvec = zeros(3,1);

    bases = [1 0 0; 0 1 0; 0 0 1];
    for i = 1:3
        nm = chosen(i);
        bvec(i) = -bc_get(bc0, nm);
        for j = 1:3
            [thb, wb, ub] = fields_local(bases(j,1), bases(j,2), bases(j,3), I1, I2, I3, s, R);
            bcb = bc_struct(thb, wb, ub, alpha);
            A(i,j) = bc_get(bcb, nm) - bc_get(bc0, nm);
        end
    end

    validar_real_finito(A, "A");
    validar_real_finito(bvec, "bvec");
    // O fechamento cinematico usa 3 BCs para determinar c1,c2,c3; pequenas perdas de condicionamento
    // podem contaminar theta, w e u mesmo quando os 6 esquemas nominais continuam validos.
    sys_info = diagnosticar_sistema_linear(A);
    if ~isnan(sys_info.rankA) & sys_info.rankA < 3 then
        error("Fechamento cinematico singular: esq=" + string(esq) + " BC=" + bc_desc);
    end
    if sys_info.quase_singular then
        if ~isnan(sys_info.rcondA) then
            error("Fechamento cinematico mal condicionado: esq=" + string(esq) + " BC=" + bc_desc + " rcond=" + string(sys_info.rcondA));
        elseif ~isnan(sys_info.detA) then
            error("Fechamento cinematico mal condicionado: esq=" + string(esq) + " BC=" + bc_desc + " det=" + string(sys_info.detA));
        else
            error("Fechamento cinematico mal condicionado: esq=" + string(esq) + " BC=" + bc_desc);
        end
    end

    c = A \ bvec;
    validar_real_finito(c, "constantes cinematicas");
    c1 = c(1); c2 = c(2); c3 = c(3);
    [theta, w, u] = fields_local(c1, c2, c3, I1, I2, I3, s, R);
    bc_res = bc_struct(theta, w, u, alpha);
    validar_real_finito(theta, "theta");
    validar_real_finito(w, "w");
    validar_real_finito(u, "u");
    validar_struct_finito(bc_res, "bc_res");
    lin_res_abs = norm(A * c - bvec, 2);
    lin_res_rel = lin_res_abs / max(norm(bvec, 2), 1d0);
    if isnan(lin_res_abs) | abs(lin_res_abs) == %inf | isnan(lin_res_rel) | abs(lin_res_rel) == %inf then
        error("Residual cinematico invalido: esq=" + string(esq));
    end
    if lin_res_rel > 1d-7 then
        error("Residual cinematico alto: esq=" + string(esq) + " BC=" + bc_desc);
    elseif lin_res_rel > 1d-9 then
        warning("Residual cinematico elevado: esq=" + string(esq) + " BC=" + bc_desc);
    end

    kin = struct("theta", theta, "w", w, "u", u, ...
                 "R", R, "alpha", alpha, ...
                 "c1", c1, "c2", c2, "c3", c3, ...
                 "bc_res", bc_res, ...
                 "lin_res_abs", lin_res_abs, "lin_res_rel", lin_res_rel, ...
                 "rankA", sys_info.rankA, "rcondA", sys_info.rcondA, "detA", sys_info.detA);
endfunction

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

// ----------------------------------------------------------------------
// RELATORIOS E PLOTAGEM
// ----------------------------------------------------------------------
function plotar_comparacao_paper(res, salvar)
    if argn(2) < 2 then
        salvar = %t;
    end

    xbar = res.x / res.l;
    P    = res.P;
    l    = res.l;
    EJ   = res.EJ;
    F_s  = res.F_s;

    paresY = list( ...
        res.N / P, ...
        res.Q / P, ...
        res.M / (P*l), ...
        res.sigma_eq * F_s / P, ...
        EJ * res.theta / (P*l^2), ...
        EJ * res.w     / (P*l^3), ...
        EJ * res.u     / (P*l^3) ...
    );
    paresLbl = ["N / P"; "Q / P"; "M / (P*l)"; "sigma_eq*F/P"; ..
                "EJ*theta/(P*l^2)"; "EJ*w/(P*l^3)"; "EJ*u/(P*l^3)"];

    scf(); clf();
    for k = 1:7
        subplot(4,2,k);
        plot(xbar, paresY(k), "LineWidth", 2);
        xgrid();
        xtitle(paresLbl(k), "x / l", paresLbl(k));
    end

    subplot(4,2,8);
    xstring(0.05, 0.9, "Residuos cinematicos da regressao interna (deve ser ~0)");
    bc = res.bc_res;
    txt = [ ...
        msprintf("uxL = %+0.3e", bc.uxL); ...
        msprintf("uyL = %+0.3e", bc.uyL); ...
        msprintf("thL = %+0.3e", bc.thL); ...
        msprintf("uxR = %+0.3e", bc.uxR); ...
        msprintf("uyR = %+0.3e", bc.uyR); ...
        msprintf("thR = %+0.3e", bc.thR); ...
        msprintf("dux = %+0.3e", bc.dux); ...
        msprintf("thM = %+0.3e", bc.thM) ...
    ];
    for i = 1:size(txt, "*")
        xstring(0.05, 0.85 - 0.08*(i-1), txt(i));
    end
    a = gca(); a.axes_visible = ["off", "off", "off"];

    if salvar then
        salvar_figura_png("comparacao_paper_figs5a10.png");
    end
endfunction

function imprimir_relatorio(res)
    mprintf("======================================================================\n");
    mprintf("  RELATORIO DE CALCULO - CENTRALIZADOR BOW-SPRING\n");
    mprintf("  Referencia: Shatskyi et al., Eng. Solid Mech. 7 (2019) 355-366\n");
    mprintf("======================================================================\n");
    mprintf("  Esquema %d:  %s\n", res.esq, res.nome);
    mprintf("  Tipo: %s / Deslocamento axial: %s\n", res.tipo, res.axial);
    mprintf("----------------------------------------------------------------------\n");

    mprintf("\n  [PASSO 1] PARAMETROS DE ENTRADA\n");
    mprintf("    b       = %8.2f mm\n", res.b*1d3);
    mprintf("    h       = %8.2f mm\n", res.h*1d3);
    mprintf("    2l      = %8.2f mm\n", 2*res.l*1d3);
    mprintf("    f       = %8.2f mm\n", res.f*1d3);
    mprintf("    E       = %8.2f GPa\n", res.E/1d9);
    mprintf("    sigma_adm = %8.2f MPa\n", res.sigma_adm/1d6);

    mprintf("\n  [PASSO 2] PARAMETROS DE SECAO\n");
    mprintf("    F = b*h       = %10.4f mm^2\n", res.F_s*1d6);
    mprintf("    J = b*h^3/12  = %10.4f mm^4\n", res.J*1d12);
    mprintf("    EJ            = %10.4e N.m^2\n", res.EJ);

    mprintf("\n  [PASSO 3] RIGIDEZ RADIAL\n");
    mprintf("    C_num = %g\n", res.C_num);
    mprintf("    C     = %10.4e N/m  = %10.4f kN/m\n", res.C, res.C/1d3);

    mprintf("\n  [PASSO 4] FORCA DE CONTATO E CONVERGENCIA\n");
    mprintf("    P     = %10.4f N\n", res.P);
    mprintf("    Delta = %10.4f mm\n", res.Delta*1d3);

    mprintf("\n  [PASSO 5] TENSAO EQUIVALENTE MAXIMA E CRITERIO NOMINAL [Eq. (22)]\n");
    mprintf("    sigma_max         = %10.4f MPa\n", res.sigma_max/1d6);
    mprintf("    posicao x/l       = %10.4f\n", res.x_max/res.l);
    mprintf("    sigma_max/sigma_adm = %10.6f\n", res.sigma_max/res.sigma_adm);

    mprintf("\n  [PASSO 6] CAPACIDADE ADMISSIVEL\n");
    mprintf("    CS       = %10.6f\n", res.CS);
    mprintf("    P_adm    = %10.4f N\n", res.P_adm);
    mprintf("    Delta_adm= %10.4f mm\n", res.Delta_adm*1d3);

    mprintf("\n  [PASSO 7] HIPOTESES, CRITERIOS INTERNOS E RESTRICOES\n");
    cfields = fieldnames(res.checks);
    for i = 1:size(cfields, "*")
        c = res.checks(cfields(i));
        mprintf("    [%s] %s\n", bool_str(c.ok), c.desc);
        mprintf("           Valor = %0.4f  |  Limite = %0.4f\n", c.valor, c.limite);
        mprintf("           Base metodologica: %s\n", c.formula);
    end
    mprintf("    Observacao metodologica: os limites numericos acima sao criterios internos do software.\n");
    mprintf("    Escopo declarado: estabilidade tangente, snap-through e ponto-limite nao sao verificados.\n");

    mprintf("\n  DIAGNOSTICO FINAL:\n");
    mprintf("    %s\n", res.regime);
    mprintf("======================================================================\n\n");
endfunction

function plotar_resultados(res)
    l  = res.l;
    xl = res.x / l;

    scf(); clf();

    subplot(3,3,1);
    xa = linspace(-l, l, 300)';
    ya = res.f * (1 - (xa / l).^2);
    ya_def = (res.f - abs(res.Delta)) * (1 - (xa / l).^2);
    plot(xa*1d3, ya*1d3, "b-");
    plot(xa*1d3, ya_def*1d3, "r--");
    xtitle("Geometria do Arco (ilustrativa)", "x [mm]", "y [mm]");
    xgrid();

    subplot(3,3,2);
    plot(xl, res.N/1d3, "k-");
    xtitle("Forca Normal N(x)", "x/l", "N [kN]");
    xgrid();

    subplot(3,3,3);
    plot(xl, res.Q/1d3, "m-");
    xtitle("Forca Cortante Q(x)", "x/l", "Q [kN]");
    xgrid();

    subplot(3,3,4);
    plot(xl, res.M/1d3, "g-");
    xtitle("Momento Fletor M(x)", "x/l", "M [kN.m]");
    xgrid();

    subplot(3,3,5);
    plot(xl, res.sigma_eq/1d6, "r-");
    xtitle("Tensao Equivalente sigma_eq(x)", "x/l", "sigma [MPa]");
    xgrid();

    subplot(3,3,6);
    xstring(0.05, 0.95, "Hipoteses, criterios internos e restricoes");
    cf = fieldnames(res.checks);
    for i = 1:size(cf, "*")
        c = res.checks(cf(i));
        xstring(0.05, 0.85 - 0.12*(i-1), bool_str(c.ok) + " - " + c.desc);
    end
    a = gca(); a.axes_visible = ["off", "off", "off"];

    subplot(3,3,7);
    plot(xl, res.theta, "b-");
    xtitle("theta(x)", "x/l", "theta [rad]"); xgrid();

    subplot(3,3,8);
    plot(xl, res.w*1d3, "b-");
    xtitle("w(x)", "x/l", "w [mm]"); xgrid();

    subplot(3,3,9);
    plot(xl, res.u*1d3, "b-");
    xtitle("u(x)", "x/l", "u [mm]"); xgrid();

    salvar_figura_png("resultado_centralizador.png");
endfunction

function resultados = comparar_esquemas(E, b, h, l, f, sigma_adm, Delta, n_pts_modelo)
    if argn(2) < 8 then
        n_pts_modelo = [];
    end
    n_pts_modelo = normalizar_n_pts(n_pts_modelo);

    resultados = list();
    mprintf("\n======================================================================\n");
    mprintf("  COMPARACAO DOS 6 ESQUEMAS - Shatskyi et al. (2019), Secao 3.3\n");
    mprintf("======================================================================\n");
    mprintf("  b=%0.1f mm  h=%0.1f mm  l=%0.1f mm  f=%0.1f mm  E=%0.0f GPa  Delta=%0.2f mm\n", ..
            b*1d3, h*1d3, l*1d3, f*1d3, E/1d9, Delta*1d3);
    mprintf("----------------------------------------------------------------------\n");
    mprintf("  Esq  Nome                    C [kN/m]    P [N]   sigma_max [MPa]   CS\n");
    mprintf("----------------------------------------------------------------------\n");

    Cvals = zeros(6,1);
    Pvals = zeros(6,1);
    Svals = zeros(6,1);
    for esq = 1:6
        r = compute_centralizer(esq, E, b, h, l, f, sigma_adm, "deslocamento", Delta, n_pts_modelo);
        resultados($+1) = r;
        Cvals(esq) = r.C / 1d3;
        Pvals(esq) = r.P;
        Svals(esq) = r.sigma_max / 1d6;
        mprintf("  %3d  %-22s  %10.2f  %8.1f  %14.2f  %8.3f\n", esq, pad_right(r.nome,22), Cvals(esq), Pvals(esq), Svals(esq), r.CS);
    end
    mprintf("----------------------------------------------------------------------\n");
    mprintf("  Razoes de rigidez:\n");
    mprintf("    C2/C1 = %0.2f  [artigo: 42.67]\n", Cvals(2)/Cvals(1));
    mprintf("    C4/C3 = %0.2f  [artigo: 21.00]\n", Cvals(4)/Cvals(3));
    mprintf("    C6/C5 = %0.2f  [artigo: 16.00]\n", Cvals(6)/Cvals(5));

    scf(); clf();
    subplot(1,3,1); bar(Cvals); xtitle("Rigidez Radial C [kN/m]", "Esquema", "C [kN/m]"); xgrid();
    subplot(1,3,2); bar(Pvals); xtitle("Forca de Contato P [N]", "Esquema", "P [N]"); xgrid();
    subplot(1,3,3); bar(Svals); xtitle("Tensao Maxima sigma_max [MPa]", "Esquema", "sigma_max [MPa]"); xgrid();
    salvar_figura_png("comparacao_esquemas.png");
endfunction

function plotar_curva_rigidez(esq, E, b, h, l, f, sigma_adm, n_pts, n_pts_modelo)
    if argn(2) < 8 then n_pts = 200; end
    if argn(2) < 9 then n_pts_modelo = []; end
    n_pts_modelo = normalizar_n_pts(n_pts_modelo);

    // Este grafico mostra a relacao P x Delta e referencias fisicas/admissiveis.
    // Ele nao deve ser lido como prova de linearidade; a aplicabilidade cinematica
    // e avaliada separadamente via max|theta| no BLOCO 7.
    Deltas = linspace(0, 0.99*f, n_pts)';
    res_ref = compute_centralizer(esq, E, b, h, l, f, sigma_adm, "deslocamento", 0.01*f, n_pts_modelo);
    C = res_ref.C;
    Ps = C * Deltas;

    res_adm = compute_centralizer(esq, E, b, h, l, f, sigma_adm, "deslocamento", 0.30*f, n_pts_modelo);
    P_adm = res_adm.P_adm;
    Delta_adm = res_adm.Delta_adm;
    Delta_max_mm = max(Deltas) * 1d3;
    P_max = max(Ps);
    P_min = min(Ps);

    scf(); clf();
    plot(Deltas*1d3, Ps, "b-");
    xtitle("Curva P-Delta do Centralizador - Esquema " + string(esq) + ": " + ESQ_NOME(esq), "Convergencia Delta [mm]", "Forca de contato P [N]");
    xgrid();
    // Referencias visuais: limite fisico Delta=f e marcas admissiveis.
    xpoly([f*1d3; f*1d3], [P_min; P_max], "lines");
    if P_adm <> %inf then
        xpoly([Delta_adm*1d3; Delta_adm*1d3], [P_min; P_max], "lines");
        xpoly([min(Deltas)*1d3; Delta_max_mm], [P_adm; P_adm], "lines");
    end
    xstring(0.03 * Delta_max_mm, 0.92 * P_max, "Criterio cinematico: verificar max|theta| no BLOCO 7");
    salvar_figura_png("curva_rigidez.png");
endfunction
