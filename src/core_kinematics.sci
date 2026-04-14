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
