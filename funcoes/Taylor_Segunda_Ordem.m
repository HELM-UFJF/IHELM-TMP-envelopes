%% Taylor_Segunda_Ordem.m
% Fluxo de potencia intervalar por serie de Taylor de 2a ordem, em
% coordenadas retangulares, conforme Sousa e Melo (Electrical Engineering,
% 104(3):1623-1633, 2022). A forma quadratica exata em delta (variacao
% das cargas) e avaliada por extensao intervalar natural: quadrados em
% [0, d^2], produtos cruzados em [-d^2, d^2]. O modulo e o angulo saem da
% conversao retangular -> polar (Caixa_Polar). Barras PV: |V| fixo.
%
%   [res, t] = Taylor_Segunda_Ordem(C, d)
%
% Entradas
%   C : caso preparado (Preparar_Caso)
%   d : incerteza (fracao)
%
% Saidas
%   res : [mlo mhi alo ahi] por barra (nb x 4)
%   t   : tempo de execucao (s)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function [res, t] = Taylor_Segunda_Ordem(C, d)

    %% a) Dados
    tic;
    nb  = C.nb;
    nr  = C.nr;
    m   = C.m;
    ePV = C.ePV;
    ul  = C.ul;
    mu  = C.mu;
    V0  = C.V0;
    S0  = C.S0;
    Gm  = real(C.Y);
    Bm  = imag(C.Y);
    Gn  = Gm(nr, nr);
    Bn  = Bm(nr, nr);
    pvm = ePV(nr);
    pos = zeros(mu, 1);
    for j = 1:mu
        pos(j) = find(nr == ul(j));
    end


    %% b) Matriz de direcoes das cargas e sensibilidade
    Bl = zeros(2*m, mu);
    for j = 1:mu
        Bl(pos(j), j)     = real(S0(ul(j)));
        Bl(m + pos(j), j) = imag(S0(ul(j)));
    end
    idx = vertcat(nr, nr + nb);
    J0  = Jacobiana_Retangular(Gm, Bm, real(V0), imag(V0), ePV);
    J0  = J0(idx, idx);
    Cc  = inv(J0);
    Gs  = Cc * Bl;
    Gr  = Gs(1:m, :);
    Gi  = Gs(m+1:2*m, :);
    Ar  = Gn * Gr - Bn * Gi;
    Ai  = Bn * Gr + Gn * Gi;


    %% c) Hessiana das equacoes de potencia (forma quadratica em delta)
    Hf = zeros(2*m, mu*mu);
    for j = 1:m
        Hp = Gr(j, :)' * Ar(j, :) + Gi(j, :)' * Ai(j, :);
        if pvm(j)
            Hq = Gr(j, :)' * Gr(j, :) + Gi(j, :)' * Gi(j, :);
        else
            Hq = Gi(j, :)' * Ar(j, :) - Gr(j, :)' * Ai(j, :);
        end
        Hf(j, :)     = Hp(:)';
        Hf(m + j, :) = Hq(:)';
    end
    Hk = -Cc * Hf;


    %% d) Extensao intervalar natural do termo quadratico
    qlo = zeros(2*m, 1);
    qhi = zeros(2*m, 1);
    for k = 1:2*m
        H      = reshape(Hk(k, :), mu, mu);
        h      = diag(H);
        S      = triu(H + H', 1);
        qlo(k) = d^2 * (sum(min(h, 0)) - sum(abs(S(:))));
        qhi(k) = d^2 * (sum(max(h, 0)) + sum(abs(S(:))));
    end


    %% e) Caixa retangular e conversao para polar
    lin              = abs(Gs) * d * ones(mu, 1);
    xlo              = vertcat(real(V0(nr)), imag(V0(nr))) - lin + qlo;
    xhi              = vertcat(real(V0(nr)), imag(V0(nr))) + lin + qhi;
    rlo              = real(V0);
    rhi              = real(V0);
    ilo              = imag(V0);
    ihi              = imag(V0);
    rlo(nr)          = xlo(1:m);
    rhi(nr)          = xhi(1:m);
    ilo(nr)          = xlo(m+1:2*m);
    ihi(nr)          = xhi(m+1:2*m);
    [ml, mh, al, ah] = Caixa_Polar(rlo, rhi, ilo, ihi);
    ml(ePV)          = abs(V0(ePV));
    mh(ePV)          = abs(V0(ePV));
    res              = [ml mh al ah];
    t                = toc;
end
