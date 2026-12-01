%% AA_Araujo.m
% Fluxo de potencia intervalar por Aritmetica Afim (AA) com injecao de
% corrente e operador de Krawczyk, conforme Araujo e Da Costa (IEEE Latin
% America Transactions, 16(7), 2018; tese de Araujo, UFJF, 2016):
%   1) A incerteza das cargas e uma forma afim (ruidos independentes em
%      [-1,1]); o residuo de corrente nominal tem raio fr.
%   2) Inicializacao: X0 = x* +- |inv(J(x*))| fr (J nominal inversa vezes o
%      residuo intervalar); a parte matricial usa aritmetica intervalar
%      comum, pois o INTLAB nao inverte matrizes em forma afim.
%   3) Iteracao com o operador de Krawczyk e interseccao X <- X inter K(X)
%      ate a variacao dos pontos medios ficar abaixo da tolerancia. Se a
%      interseccao for vazia, mantem-se a caixa anterior (o metodo da
%      referencia nao certifica o conjunto).
%
%   [res, t] = AA_Araujo(C, d)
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
function [res, t] = AA_Araujo(C, d)

    %% a) Dados e inicializacao afim
    tic;
    K          = Dados_CIM(C, d);
    m          = K.m;
    nu         = K.nu;
    xs         = K.xs;
    pvix       = K.pvix;
    [J0l, J0h] = Jacobiana_CIM(K.Gn, K.Bn, xs, xs, K.P0, K.Q0, K.alf, pvix, m, nu);
    J0         = (J0l + J0h) / 2;
    C0         = inv(J0);
    r0         = abs(C0) * K.fr;
    Xl         = xs - r0;
    Xh         = xs + r0;
    Xl0        = Xl;
    Xh0        = Xh;


    %% b) Iteracao de Krawczyk com interseccao
    dprev = Inf;
    for it = 1:200
        [Jl, Jh] = Jacobiana_CIM(K.Gn, K.Bn, Xl, Xh, K.P0, K.Q0, K.alf, pvix, m, nu);
        Jc       = (Jl + Jh) / 2;
        Jrd      = (Jh - Jl) / 2;
        Cc       = inv(Jc);
        Mc       = eye(nu) - Cc * Jc;
        Mr       = abs(Cc) * Jrd;
        xc       = (Xl + Xh) / 2;
        xr       = (Xh - Xl) / 2;
        dc       = xc - xs;
        Kc       = xs + Mc * dc;
        Kr       = abs(Cc) * K.fr + abs(Mc) * xr + Mr * (abs(dc) + xr);
        Nl       = max(Xl, Kc - Kr);
        Nh       = min(Xh, Kc + Kr);
        % interseccao vazia: volta a caixa de inicializacao
        if any(Nl > Nh)
            Xl = Xl0;
            Xh = Xh0;
            break;
        end
        Xl   = Nl;
        Xh   = Nh;
        dnew = sum(Xh - Xl);
        if abs(dnew - dprev) / 2 < 1e-9
            break;
        end
        dprev = dnew;
    end


    %% c) Saida
    res = Caixa_Para_Polar_Res(C, Xl, Xh);
    t   = toc;
end
