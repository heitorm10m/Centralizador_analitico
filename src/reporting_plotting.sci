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
