%% MC_Holomorfico.m
% Monte Carlo holomorfico adaptativo (sem Newton-Raphson). Cada amostra e
% resolvida pelo HELM canonico (com ou sem limites de reativo).
%
% Distribuicao das cargas incertas: normal de media 1 e desvio d/3,
% truncada em +-d (banda de 3 sigma). Parada: a variacao maxima do desvio
% padrao de |V| e de theta entre verificacoes consecutivas (a cada
% "bloco" amostras) fica abaixo de "tol" em 3 verificacoes seguidas.
%
%   M = MC_Holomorfico(C, d, bloco, nmax, tol, usaLimites, semente)
%
% Entradas
%   C          : caso preparado (Preparar_Caso)
%   d          : incerteza (fracao)
%   bloco      : amostras entre verificacoes de convergencia
%   nmax       : numero maximo de amostras
%   tol        : tolerancia da variacao do desvio padrao
%   usaLimites : true para aplicar limites de reativo (Resolve_Limites_Q)
%   semente    : semente do gerador aleatorio
%
% Saida (campos de M)
%   mag, ang   : [min max] de |V| e de theta por barra (nb x 2)
%   desv       : desvio padrao de [|V| theta] (nb x 2)
%   Qg         : [min max] do reativo gerado nas barras de geracao
%                (ref e PV) quando usaLimites (nb_ger x 2)
%   barrasQg   : numeros das barras de geracao
%   N          : numero de amostras usadas
%   t          : tempo de execucao (s)
%   trocas     : amostras cujo conjunto de barras em limite difere do nominal
%   convergiu  : true se o criterio de parada foi atingido
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function M = MC_Holomorfico(C, d, bloco, nmax, tol, usaLimites, semente)

    global NFALLBACK
    if isempty(NFALLBACK)
        NFALLBACK = 0;
    end
    f0 = NFALLBACK;


    %% a) Dados
    rng(semente);
    D   = C.D;
    nb  = C.nb;
    mu  = C.mu;
    ul  = C.ul;
    gb  = vertcat(C.ref, C.pv);
    at0 = [];
    if usaLimites
        [~, ~, at0] = Resolve_Limites_Q(D, D.Sesp);
    end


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
            % carga ~ normal truncada em +-3 sigma (reamostra as que excedem)
            z    = randn(mu, 1);
            ruim = abs(z) > 3;
            while any(ruim)
                z(ruim) = randn(sum(ruim), 1);
                ruim    = abs(z) > 3;
            end
            l     = ones(nb, 1);
            l(ul) = 1 + (d / 3) * z;
            % resolve a amostra
            if usaLimites
                [V, ~, atm]  = Resolve_Limites_Q(D, D.Sesp .* l, at0);
                trocas       = trocas + any(atm ~= at0);
                Qs           = imag(V .* conj(C.Y * V)) + D.Qd;
                Qm(:, n + 1) = Qs(gb);
            else
                V = Resolve_HELM(D, D.Sesp .* l);
            end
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
    M.Qg        = [min(Qm(:, 1:n), [], 2), max(Qm(:, 1:n), [], 2)];
    M.barrasQg  = gb;
    M.N         = n;
    M.t         = t;
    M.trocas    = trocas;
    M.convergiu = convergiu;
    M.fallback  = NFALLBACK - f0;
end
