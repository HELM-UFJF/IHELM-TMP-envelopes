%% Envelope_IHELM_TMP_GD.m
% Envelope do IHELM/TMP com cargas e geracao distribuida (GD) incertas.
% Cada carga PQ varia em [1-d, 1+d] (fator de potencia constante) e cada GD
% varia em [1-dG, 1+dG] da sua potencia nominal, de forma independente. As
% barras PV e a de referencia sao fixas. Mesmo procedimento do
% Envelope_IHELM_TMP: sinais da sensibilidade holomorfica, cantos por HELM
% e verificacao por Jacobiana e por vertices aleatorios. Sem GD (C sem o
% campo gd) o resultado coincide com o de Envelope_IHELM_TMP.
%
%   R = Envelope_IHELM_TMP_GD(C, d, dG, nvert, nt, semente)
%
% Entradas
%   C       : caso preparado (Preparar_Caso) e, opcionalmente, Adicionar_GD
%   d       : incerteza relativa das cargas (ex.: 0.05)
%   dG      : incerteza relativa da GD (ex.: 0.20)
%   nvert   : numero de vertices aleatorios de verificacao
%   nt      : numero de termos da serie das derivadas
%   semente : semente do gerador aleatorio
%
% Saida (campos de R)
%   mag, ang         : envelope exato sob monotonicidade (nb x 2)
%   magInfl, angInfl : envelope com inflacao pelas inversoes de sinal
%   flips            : numero maximo de inversoes por barra (nb x 2)
%   excesso          : maior excesso de um vertice aleatorio fora do hull
%   nPadroes         : numero de padroes de sinal distintos
%   tempos           : [t_sensibilidade t_cantos t_vertices] em s
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function R = Envelope_IHELM_TMP_GD(C, d, dG, nvert, nt, semente)

    %% a) Dados e parametros incertos
    rng(semente);
    D   = C.D;
    nb  = C.nb;
    nr  = C.nr;
    m   = C.m;
    pv  = C.pv;
    ePV = C.ePV;
    ul  = C.ul;
    V1  = C.V0;
    S0  = C.S0;
    Gm  = real(C.Y);
    Bm  = imag(C.Y);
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


    %% b) Etapa 2: sensibilidade holomorfica e padroes de sinal
    tic;
    [dV, V0, ~] = HELM_Derivada_PV(D, S0, nt, true, barrasP, dirsP);
    t2          = toc;
    dmag        = (real(V0) .* real(dV) + imag(V0) .* imag(dV)) ./ abs(V0);
    dang        = (real(V0) .* imag(dV) - imag(V0) .* real(dV)) ./ abs(V0).^2;
    % saidas: |V| das barras PQ (tipo 1) e theta de todas as nao ref (tipo 2)
    pq    = setdiff(nr, pv);
    tipo  = vertcat(ones(numel(pq), 1), 2 * ones(m, 1));
    barra = vertcat(pq, nr);
    nout  = numel(barra);
    Smat  = zeros(nout, nP);
    for o = 1:nout
        if tipo(o) == 1
            g = dmag(barra(o), :);
        else
            g = dang(barra(o), :);
        end
        s = sign(g);
        s(s == 0) = 1;
        Smat(o, :) = s;
    end
    [U, ~, ic] = unique(Smat, 'rows');
    nU         = size(U, 1);


    %% c) Etapa 3: cantos e verificacao por Jacobiana
    tic;
    lo    = zeros(nout, 1);
    hi    = zeros(nout, 1);
    infl  = zeros(nout, 1);
    nflip = zeros(nout, 1);
    idx   = vertcat(nr, nr + nb);
    % direcao de cada parametro nas equacoes (P e Q das barras nao ref)
    Sg = zeros(2 * m, nP);
    for j = 1:nP
        q            = find(nr == barrasP(j));
        Sg(q, j)     = real(dirsP(j));
        Sg(m + q, j) = imag(dirsP(j)) * ~ePV(barrasP(j));
    end
    for u = 1:nU
        outs = find(ic == u);
        s    = U(u, :)';
        % duas solucoes do HELM: p = 1 - w*s e p = 1 + w*s
        Vc = cell(2, 1);
        for c = 1:2
            p = 1 + (3 - 2*c) * s .* largP;
            Vc{c} = Resolve_HELM(D, Injecao_Parametros(Sbase, barrasP, dirsP, p));
        end
        % Jacobiana nos estados dos cantos (somente verificacao)
        Gc = cell(2, 1);
        for c = 1:2
            J = Jacobiana_Retangular(Gm, Bm, real(Vc{c}), imag(Vc{c}), ePV);
            J = J(idx, idx);
            Gc{c} = J \ Sg;
        end
        for o = outs'
            b = barra(o);
            if tipo(o) == 1
                v    = [abs(Vc{1}(b)), abs(Vc{2}(b))];
                gnom = dmag(b, :);
            else
                v    = [angle(Vc{1}(b)), angle(Vc{2}(b))];
                gnom = dang(b, :);
            end
            lo(o) = min(v);
            hi(o) = max(v);
            % sinais da sensibilidade nos cantos
            q = find(nr == b);
            for c = 1:2
                gr = Gc{c}(q, :);
                gi = Gc{c}(m + q, :);
                if tipo(o) == 1
                    gcc = (real(Vc{c}(b)) * gr + imag(Vc{c}(b)) * gi) / abs(Vc{c}(b));
                else
                    gcc = (real(Vc{c}(b)) * gi - imag(Vc{c}(b)) * gr) / abs(Vc{c}(b))^2;
                end
                fl       = (sign(gcc) ~= s') & (abs(gcc) > 1e-12);
                nflip(o) = max(nflip(o), sum(fl));
                infl(o)  = max(infl(o), sum(largP(fl)' .* (abs(gnom(fl)) + abs(gcc(fl)))));
            end
        end
    end
    t3 = toc;


    %% d) Etapa 4: vertices aleatorios (verificacao adversarial)
    tic;
    exc = zeros(nout, 1);
    for t = 1:nvert
        p = 1 + largP .* sign(randn(nP, 1));
        V = Resolve_HELM(D, Injecao_Parametros(Sbase, barrasP, dirsP, p));
        for o = 1:nout
            b = barra(o);
            if tipo(o) == 1
                x = abs(V(b));
            else
                x = angle(V(b));
            end
            exc(o) = max([exc(o), lo(o) - x, x - hi(o)]);
        end
    end
    t4 = toc;


    %% e) Montagem das saidas (barras fixas mantem o valor nominal)
    mag    = repmat(abs(V1), 1, 2);
    ang    = repmat(angle(V1), 1, 2);
    magInf = mag;
    angInf = ang;
    flips  = zeros(nb, 2);
    for o = 1:nout
        b = barra(o);
        if tipo(o) == 1
            mag(b, :)    = [lo(o), hi(o)];
            magInf(b, :) = [lo(o) - infl(o), hi(o) + infl(o)];
            flips(b, 1)  = nflip(o);
        else
            ang(b, :)    = [lo(o), hi(o)];
            angInf(b, :) = [lo(o) - infl(o), hi(o) + infl(o)];
            flips(b, 2)  = nflip(o);
        end
    end
    R.mag      = mag;
    R.ang      = ang;
    R.magInfl  = magInf;
    R.angInfl  = angInf;
    R.flips    = flips;
    R.excesso  = max(exc);
    R.nPadroes = nU;
    R.tempos   = [t2, t3, t4];
end
