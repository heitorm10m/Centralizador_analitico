// ======================================================================
//  CONFIGURACAO GLOBAL DO PROJETO
// ======================================================================
//
//  OBSERVACAO METODOLOGICA:
//  - As equacoes mecanicas seguem o modelo analitico de referencia.
//  - Limites numericos usados pelo software para aplicabilidade sao criterios
//    operacionais internos; eles nao devem ser lidos como constantes
//    universais extraidas diretamente do paper.
//  - A comparacao externa/analitica cobre N/P, Q/P, M/(P*l) e sig_FP;
//    theta, w e u sao acompanhados por regressao interna da reconstrucao
//    cinematica em malha fina.
//  - Estabilidade tangente, snap-through e ponto-limite estao fora do escopo
//    deste script.
//  - A API grafica do SCILAB e diferente da do matplotlib; por isso a parte
//    visual foi adaptada para as primitivas nativas do SCILAB.

global ESQ_NOME ESQ_TIPO ESQ_AXIAL ESQ_CNUM ESQ_DESC;
global PONTOS_PAPER TOL_POR_CAMPO MAIN_DIR PROJECT_ROOT OUTPUT_DIR OUTPUT_IMAGES_DIR N_PTS_DEFAULT;

MAIN_DIR = get_absolute_file_path();
PROJECT_ROOT = fullpath(fullfile(MAIN_DIR, ".."));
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
