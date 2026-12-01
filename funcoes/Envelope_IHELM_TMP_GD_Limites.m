%% Envelope_IHELM_TMP_GD_Limites.m
% Envelope intervalar holomorfico (IHELM/TMP) com incerteza nas cargas PQ e
% na geracao distribuida (GD), e com limites de potencia reativa dos
% geradores convencionais (PV -> PQ). Combina Envelope_IHELM_TMP_GD
% (parametros incertos: cargas e GD) com Envelope_IHELM_TMP_Limites
% (laco de comutacao em cada solucao de canto).
%
% Os padroes de sinal usam as sensibilidades de |V|, de theta e do Q
% gerado em relacao a todos os parametros (cargas e GD), na configuracao
% nominal de limites. O hull e a uniao dos pontos de canto (todos sao
% solucoes validas). Verificacao a posteriori por vertices aleatorios. O
% limite de Q da barra de referencia nao e imposto (apenas informado).
%
%   R = Envelope_IHELM_TMP_GD_Limites(C, d, dG, nvert, nt, semente)
%
% Entradas
%   C       : caso preparado com GD (Preparar_Caso + Adicionar_GD)
%   d       : incerteza das cargas (fracao)
%   dG      : incerteza da GD (fracao)
%   nvert   : numero de vertices aleatorios de verificacao
%   nt      : numero de termos da serie das derivadas
%   semente : semente do gerador aleatorio
%
% Saida (campos de R)
%   V1       : solucao nominal com limites
%   mag, ang : envelope de |V| e theta (nb x 2)
%   Qg       : envelope do reativo gerado (ref e PV) (ng x 2)
%   barrasQg : numeros das barras de geracao
%   ativo0   : barras em limite no caso nominal (+1 Qmax, -1 Qmin)
%   nPadroes, nSolucoes, nTrocas : estatisticas dos cantos
%   excesso  : maior excesso de um vertice fora do hull
%   tempos   : [t_nominal+cantos t_vertices] em s
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function R = Envelope_IHELM_TMP_GD_Limites(C, d, dG, nvert, nt, semente)

    %% a) Dados e parametros incertos
    rng(semente);
    D  = C.D;
    nb = C.nb;
    nr = C.nr;
    Y  = C.Y;
    gb = vertcat(C.ref, C.pv);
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
    % parametros: primeiro as cargas, depois as GD
    barrasP = vertcat(ul, gd);
    dirsP   = vertcat(Scarga(ul), Sgd(gd));
    largP   = vertcat(d * ones(numel(ul), 1), dG * ones(numel(gd), 1));
    nP      = numel(barrasP);
    Sbase   = D.Sesp;


    %% b) Caso nominal com limites e sensibilidades
    tic;
    [V1, D2, at0] = Resolve_Limites_Q(D, Sbase);
    Q1            = imag(V1 .* conj(Y * V1)) + D.Qd;
    U             = Padroes_Sinal(V1, D2, Y, gb, nr, nt, barrasP, dirsP);


    %% c) Cantos com comutacao PV -> PQ e refinamento dos padroes
    % Quando um canto muda o conjunto ativo, as sensibilidades naquela
    % configuracao podem ter sinais diferentes dos nominais. Os padroes de
    % sinal desses cantos sao calculados e, se forem novos, geram novos
    % cantos (ate o fechamento ou o limite nmaxU).
    loM    = abs(V1);
    hiM    = abs(V1);
    loA    = angle(V1);
    hiA    = angle(V1);
    loQ    = Q1(gb);
    hiQ    = Q1(gb);
    nsol   = 0;
    nmud   = 0;
    nmaxU  = 60;
    feitos = zeros(0, size(U, 2));
    fila   = U;
    while ~isempty(fila) && size(feitos, 1) < nmaxU
        novos = zeros(0, size(U, 2));
        for k = 1:size(fila, 1)
            feitos = vertcat(feitos, fila(k, :));
            for sg = [-1 1]
                p                = 1 + sg * largP .* fila(k, 1:nP)';
                Sv               = Injecao_Parametros(Sbase, barrasP, dirsP, p);
                [Vc, D2c, atc]   = Resolve_Limites_Q(D, Sv, at0);
                Qc               = imag(Vc .* conj(Y * Vc)) + D.Qd;
                nsol             = nsol + 1;
                loM              = min(loM, abs(Vc));
                hiM              = max(hiM, abs(Vc));
                loA              = min(loA, angle(Vc));
                hiA              = max(hiA, angle(Vc));
                loQ              = min(loQ, Qc(gb));
                hiQ              = max(hiQ, Qc(gb));
                if any(atc ~= at0)
                    nmud = nmud + 1;
                    Sc   = Padroes_Sinal(Vc, D2c, Y, gb, nr, nt, barrasP, dirsP);
                    for r = 1:size(Sc, 1)
                        if ~any(ismember(vertcat(feitos, novos, fila), Sc(r, :), 'rows'))
                            novos = vertcat(novos, Sc(r, :));
                        end
                    end
                end
            end
        end
        fila = novos;
    end
    nU = size(feitos, 1);
    t1 = toc;


    %% d) Vertices aleatorios (verificacao a posteriori)
    tic;
    exc = 0;
    for t = 1:nvert
        p     = 1 + largP .* (2 * (rand(nP, 1) > 0.5) - 1);
        Sv    = Injecao_Parametros(Sbase, barrasP, dirsP, p);
        Vc    = Resolve_Limites_Q(D, Sv, at0);
        Qc    = imag(Vc .* conj(Y * Vc)) + D.Qd;
        exc   = max(vertcat(exc, loM - abs(Vc), abs(Vc) - hiM, loA - angle(Vc), angle(Vc) - hiA, loQ - Qc(gb), Qc(gb) - hiQ));
    end
    t2 = toc;


    %% e) Saida
    R.V1        = V1;
    R.mag       = [loM, hiM];
    R.ang       = [loA, hiA];
    R.Qg        = [loQ, hiQ];
    R.Qnominal  = Q1(gb);
    R.barrasQg  = gb;
    R.ativo0    = at0;
    R.nPadroes  = nU;
    R.nSolucoes = nsol;
    R.nTrocas   = nmud;
    R.excesso   = exc;
    R.tempos    = [t1, t2];
end


%% Padroes de sinal das sensibilidades de |V|, theta e Q gerado
% Linhas unicas da matriz de sinais (saidas x parametros), calculadas na
% configuracao (V, D2) dada.
function U = Padroes_Sinal(V, D2, Y, gb, nr, nt, barrasP, dirsP)

    nP          = numel(barrasP);
    S0          = V .* conj(Y * V);
    [dV, V0, ~] = HELM_Derivada_PV(D2, S0, nt, true, barrasP, dirsP);
    dmag        = (real(V0) .* real(dV) + imag(V0) .* imag(dV)) ./ abs(V0);
    dang        = (real(V0) .* imag(dV) - imag(V0) .* real(dV)) ./ abs(V0).^2;
    YV          = Y * V0;
    dYV         = Y * dV;
    dS          = dV .* repmat(conj(YV), 1, nP) + repmat(V0, 1, nP) .* conj(dYV);
    dQ          = imag(dS(gb, :));
    G           = vertcat(dmag(nr, :), dang(nr, :), dQ);
    % saidas com sensibilidade numericamente nula (como |V| de barras PV
    % controladas) nao informam cantos e sao descartadas; entradas nulas de
    % saidas validas recebem sinal +1
    G           = G(max(abs(G), [], 2) > 1e-10, :);
    Smat        = sign(G);
    Smat(abs(G) <= 1e-10) = 1;
    U = unique(Smat, 'rows');
end
