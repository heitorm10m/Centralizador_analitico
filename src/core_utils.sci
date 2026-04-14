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
