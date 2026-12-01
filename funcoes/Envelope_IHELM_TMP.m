%% Envelope_IHELM_TMP.m
% Envelope intervalar holomorfico por cantos (IHELM/TMP), sem Newton-Raphson.
%
%   Etapa 1: HELM canonico com Wynn (solucao nominal, em Preparar_Caso).
%   Etapa 2: sensibilidade holomorfica dV/dlambda (derivada da recursao do
%            HELM, barras PV com |V| fixo) -> sinal de cada sensibilidade.
%   Etapa 3: cada saida (|V| das barras PQ e theta das barras nao
%            referencia) e monotona em cada carga quando os sinais sao
%            constantes; os extremos ocorrem em cantos do hipercubo
%            lambda = 1 +- d*sinal. Cada padrao de sinais distinto custa 2
%            solucoes do HELM canonico.
%   Etapa 4: verificacao a posteriori: sinais das sensibilidades nos
%            estados dos cantos (Jacobiana, so verificacao) e vertices
%            aleatorios. Inversoes de sinal sao cobertas por inflacao.
%
%   R = Envelope_IHELM_TMP(C, d, nvert, nt, semente)
%
% Entradas
%   C       : caso preparado (Preparar_Caso)
%   d       : incerteza (fracao, ex.: 0.05)
%   nvert   : numero de vertices aleatorios de verificacao
%   nt      : numero de termos da serie das derivadas
%   semente : semente do gerador aleatorio
%
% Saida (campos de R)
%   mag, ang         : envelope exato sob monotonicidade (nb x 2)
%   magInfl, angInfl : envelope com inflacao pelas inversoes de sinal
%   linMag, linAng   : envelope linear de 1a ordem (nb x 2)
%   flips            : numero maximo de inversoes por barra (nb x 2)
%   excesso          : maior excesso de um vertice aleatorio fora do hull
%   nPadroes         : numero de padroes de sinal distintos
%   tempos           : [t_sensibilidade t_cantos t_vertices] em s
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function R = Envelope_IHELM_TMP(C, d, nvert, nt, semente)

    %% a) Dados
    rng(semente);
    D   = C.D;
    nb  = C.nb;
    nr  = C.nr;
    m   = C.m;
    pv  = C.pv;
    ePV = C.ePV;
    ul  = C.ul;
    mu  = C.mu;
    cu  = C.cu;
    V1  = C.V0;
    S0  = C.S0;
    Gm  = real(C.Y);
    Bm  = imag(C.Y);


    %% b) Etapa 2: sensibilidade holomorfica e padroes de sinal
    tic;
    [dV, V0, ~] = HELM_Derivada_PV(D, S0, nt, true);
    t2          = toc;
    dmag        = (real(V0) .* real(dV) + imag(V0) .* imag(dV)) ./ abs(V0);
    dang        = (real(V0) .* imag(dV) - imag(V0) .* real(dV)) ./ abs(V0).^2;
    dmag        = dmag(:, ul);
    dang        = dang(:, ul);
    % saidas: |V| das barras PQ (tipo 1) e theta de todas as nao ref (tipo 2)
    pq    = setdiff(nr, pv);
    tipo  = vertcat(ones(numel(pq), 1), 2 * ones(m, 1));
    barra = vertcat(pq, nr);
    nout  = numel(barra);
    Smat  = zeros(nout, mu);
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
    Sg    = vertcat(diag(real(S0(nr))), diag(imag(S0(nr)) .* ~ePV(nr)));
    Sg    = Sg(:, cu);
    for u = 1:nU
        outs = find(ic == u);
        s    = U(u, :)';
        % duas solucoes do HELM: lambda = 1 - d*s e lambda = 1 + d*s
        Vc = cell(2, 1);
        for c = 1:2
            l     = ones(nb, 1);
            l(ul) = 1 + (3 - 2*c) * s * d;
            Vc{c} = Resolve_HELM(D, D.Sesp .* l);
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
                infl(o)  = max(infl(o), d * sum(abs(gnom(fl)) + abs(gcc(fl))));
            end
        end
    end
    t3 = toc;


    %% d) Etapa 4: vertices aleatorios (verificacao adversarial)
    tic;
    exc = zeros(nout, 1);
    for t = 1:nvert
        l     = ones(nb, 1);
        l(ul) = 1 + d * sign(randn(mu, 1));
        V     = Resolve_HELM(D, D.Sesp .* l);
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
    rmag = d * sum(abs(dmag), 2);
    rang = d * sum(abs(dang), 2);
    R.mag      = mag;
    R.ang      = ang;
    R.magInfl  = magInf;
    R.angInfl  = angInf;
    R.linMag   = [abs(V1) - rmag, abs(V1) + rmag];
    R.linAng   = [angle(V1) - rang, angle(V1) + rang];
    R.flips    = flips;
    R.excesso  = max(exc);
    R.nPadroes = nU;
    R.tempos   = [t2, t3, t4];
end
