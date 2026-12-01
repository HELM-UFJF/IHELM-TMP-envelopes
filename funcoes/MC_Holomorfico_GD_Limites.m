%% MC_Holomorfico_GD_Limites.m
% Monte Carlo adaptativo de referencia com incerteza nas cargas PQ e na GD
% e com limites de reativo dos geradores convencionais (PV -> PQ), usando o
% mesmo solver holomorfico (sem Newton-Raphson). Amostras normais de
% media 1 e sigma d/3 (cargas) e dG/3 (GD), truncadas em +-3 sigma. Para
% quando a variacao do desvio padrao de |V| e theta entre blocos fica
% abaixo de tol por tres blocos consecutivos.
%
%   M = MC_Holomorfico_GD_Limites(C, d, dG, bloco, nmax, tol, semente)
%
% Saida (campos de M): mag, ang, desv, Qg (envelope do reativo gerado),
% barrasQg, N, t, trocas (amostras com conjunto ativo diferente do
% nominal), convergiu.
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function M = MC_Holomorfico_GD_Limites(C, d, dG, bloco, nmax, tol, semente)

    global NFALLBACK
    if isempty(NFALLBACK)
        NFALLBACK = 0;
    end
    f0 = NFALLBACK;


    %% a) Dados e parametros incertos
    rng(semente);
    D  = C.D;
    nb = C.nb;
    ul = C.ul;
    gb = vertcat(C.ref, C.pv);
    if isfield(C, 'gd')
        gd     = C.gd;
        Scarga = C.Scarga;
        Sgd    = C.Sgd;
    else
        gd     = zeros(0, 1);
        Scarga = D.Sesp;
        Sgd    = zeros(nb, 1);
    end
    barrasP = vertcat(ul, gd);
    dirsP   = vertcat(Scarga(ul), Sgd(gd));
    largP   = vertcat(d * ones(numel(ul), 1), dG * ones(numel(gd), 1));
    nP      = numel(barrasP);
    [~, ~, at0] = Resolve_Limites_Q(D, D.Sesp);


    %% b) Laco adaptativo
    Mm        = zeros(nb, nmax);
    Am        = zeros(nb, nmax);
    Qm        = zeros(numel(gb), nmax);
    n         = 0;
    sprev     = [];
    cont      = 0;
    trocas    = 0;
    convergiu = false;
    tic;
    while n < nmax && ~convergiu
        for s = 1:bloco
            % normal truncada em +-3 sigma (reamostra as que excedem)
            z    = randn(nP, 1);
            ruim = abs(z) > 3;
            while any(ruim)
                z(ruim) = randn(sum(ruim), 1);
                ruim    = abs(z) > 3;
            end
            p            = 1 + (largP / 3) .* z;
            Sv           = Injecao_Parametros(D.Sesp, barrasP, dirsP, p);
            [V, ~, atm]  = Resolve_Limites_Q(D, Sv, at0);
            trocas       = trocas + any(atm ~= at0);
            Qs           = imag(V .* conj(C.Y * V)) + D.Qd;
            n            = n + 1;
            Mm(:, n)     = abs(V);
            Am(:, n)     = angle(V);
            Qm(:, n)     = Qs(gb);
        end
        % criterio de parada
        snow = vertcat(std(Mm(:, 1:n), 0, 2), std(Am(:, 1:n), 0, 2));
        if ~isempty(sprev)
            if max(abs(snow - sprev)) < tol
                cont = cont + 1;
            else
                cont = 0;
            end
            if cont >= 3
                convergiu = true;
            end
        end
        sprev = snow;
    end
    t = toc;


    %% c) Saida
    M.mag       = [min(Mm(:, 1:n), [], 2), max(Mm(:, 1:n), [], 2)];
    M.ang       = [min(Am(:, 1:n), [], 2), max(Am(:, 1:n), [], 2)];
    M.desv      = [std(Mm(:, 1:n), 0, 2), std(Am(:, 1:n), 0, 2)];
    M.Qg        = [min(Qm(:, 1:n), [], 2), max(Qm(:, 1:n), [], 2)];
    M.barrasQg  = gb;
    M.N         = n;
    M.t         = t;
    M.trocas    = trocas;
    M.convergiu = convergiu;
    M.fallback  = NFALLBACK - f0;
end
