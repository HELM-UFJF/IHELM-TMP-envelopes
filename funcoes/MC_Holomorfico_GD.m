%% MC_Holomorfico_GD.m
% Monte Carlo adaptativo, holomorfico (HELM canonico), com cargas e geracao
% distribuida incertas. Cada parametro segue uma normal truncada em +-3
% sigma, com 3 sigma igual a meia largura (d para as cargas, dG para a GD).
% Parada: variacao do desvio padrao abaixo de tol por tres blocos seguidos.
% Sem Newton-Raphson.
%
%   M = MC_Holomorfico_GD(C, d, dG, bloco, nmax, tol, semente)
%
% Entradas
%   C       : caso preparado (Preparar_Caso) e Adicionar_GD
%   d, dG   : incerteza relativa das cargas e da GD
%   bloco   : amostras entre as verificacoes do criterio de parada
%   nmax    : numero maximo de amostras
%   tol     : tolerancia sobre a variacao do desvio padrao
%   semente : semente do gerador aleatorio
%
% Saida (campos de M)
%   mag, ang : minimo e maximo amostrados (nb x 2)
%   desv     : desvio padrao de |V| e theta (nb x 2)
%   N, t     : amostras usadas e tempo [s]
%   convergiu: verdadeiro se o criterio de parada foi atendido
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function M = MC_Holomorfico_GD(C, d, dG, bloco, nmax, tol, semente)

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


    %% b) Laco adaptativo
    Mm        = zeros(nb, nmax);
    Am        = zeros(nb, nmax);
    n         = 0;
    sprev     = [];
    cont      = 0;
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
            p        = 1 + (largP / 3) .* z;
            V        = Resolve_HELM(D, Injecao_Parametros(D.Sesp, barrasP, dirsP, p));
            n        = n + 1;
            Mm(:, n) = abs(V);
            Am(:, n) = angle(V);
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
    M.N         = n;
    M.t         = t;
    M.convergiu = convergiu;
    M.fallback  = NFALLBACK - f0;
end
