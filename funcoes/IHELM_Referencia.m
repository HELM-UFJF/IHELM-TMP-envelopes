%% IHELM_Referencia.m
% Emulacao em MATLAB puro do IHELM original (Lima, Melo e Passos Filho,
% EPSR 226, 2024; codigo HPFpq.m): todas as barras como PQ, discos
% complexos (centro + raio) propagados na recursao do HELM e aproximantes
% de Pade das series inferior e superior. A caixa retangular resultante
% e convertida em modulo e angulo. Este codigo NAO usa o INTLAB; para a
% validacao final, rode o HPFpq.m original com o INTLAB (ver LEIAME).
%
%   [res, nterm, ok, t] = IHELM_Referencia(C, d)
%
% Entradas
%   C : caso preparado (Preparar_Caso)
%   d : incerteza (fracao)
%
% Saidas
%   res   : [mlo mhi alo ahi] por barra (nb x 4)
%   nterm : numero de termos usados
%   ok    : true se todos os limites sao finitos
%   t     : tempo de execucao (s)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function [res, nterm, ok, t] = IHELM_Referencia(C, d)

    %% a) Dados e matriz constante (todas as barras PQ)
    tic;
    nb            = C.nb;
    nr            = C.nr;
    ref           = C.ref;
    V0            = C.V0;
    S0            = C.S0;
    Y             = C.Y;
    Ysh           = sum(Y, 2);
    Ytr           = Y - diag(Ysh);
    Ytr(ref, :)   = 0;
    Ytr(ref, ref) = 1;
    Ai2           = inv(Ytr);
    Aab           = abs(Ai2);
    Sb            = S0;
    Sb(ref)       = 0;
    rP            = zeros(nb, 1);
    rP(C.unc)     = d * (abs(real(S0(C.unc))) + abs(imag(S0(C.unc))));


    %% b) Recursao do HELM com propagacao do raio dos discos
    Vc   = ones(nb, 1);
    Wc   = ones(nb, 1);
    rho  = zeros(nb, 1);
    kk   = 2;
    delS = 1;
    while delS > 1e-6 && kk < 200
        if kk == 2
            PQ0      = conj(Sb) - Ysh;
            PQ0(ref) = V0(ref) - 1;
            rr       = zeros(nb, 1);
        else
            PQ0      = conj(Sb .* Wc(:, kk-1)) - Ysh .* Vc(:, kk-1);
            PQ0(ref) = 0;
            rr       = rP .* abs(Wc(:, kk-1));
            rr(ref)  = 0;
        end
        Vc(:, kk)  = Ai2 * PQ0;
        rho(:, kk) = Aab * rr;
        acc        = zeros(nb, 1);
        for i = 1:kk-1
            acc = acc + Vc(:, i+1) .* Wc(:, kk-i);
        end
        Wc(:, kk) = -acc;
        VV        = sum(Vc, 2);
        Sc        = VV .* conj(Y * VV);
        delS      = max(abs(Sb(nr) - Sc(nr)));
        kk        = kk + 1;
    end
    nterm = kk - 1;


    %% c) Pade das series inferior e superior
    Vlo = zeros(nb, 1);
    Vhi = zeros(nb, 1);
    for b = 1:nb
        slo = Vc(b, :).' - (1 + 1j) * rho(b, :).';
        shi = Vc(b, :).' + (1 + 1j) * rho(b, :).';
        try
            Vlo(b) = conj(pade(slo, nterm));
            Vhi(b) = conj(pade(shi, nterm));
        catch
            Vlo(b) = NaN;
            Vhi(b) = NaN;
        end
    end
    Vlo(ref) = V0(ref);
    Vhi(ref) = V0(ref);


    %% d) Caixa retangular e conversao polar
    rlo              = min(real(Vlo), real(Vhi));
    rhi              = max(real(Vlo), real(Vhi));
    ilo              = min(imag(Vlo), imag(Vhi));
    ihi              = max(imag(Vlo), imag(Vhi));
    [ml, mh, al, ah] = Caixa_Polar(rlo, rhi, ilo, ihi);
    res              = [ml mh al ah];
    ok               = all(isfinite(res(:)));
    t                = toc;
end
