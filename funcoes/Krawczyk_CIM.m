%% Krawczyk_CIM.m
% Fluxo de potencia intervalar pelo operador de Krawczyk na formulacao de
% injecao de corrente retangular, conforme Pereira, Da Costa e Rosa
% (IJEPES 43(1):1106-1113, 2012):
%     K(X) = x* - C f(x*) + (I - C J(X)) (X - x*),   X <- X interseccao K(X)
% com C = inv(mid J(X0)) e J(X) intervalar (Jacobiana_CIM). O metodo exige
% uma caixa inicial X0 tal que K(X0) esteja contida em X0 (certificado). A
% caixa inicial e procurada numa grade de raios relativos.
%
%   [res, ok, rmax, t] = Krawczyk_CIM(C, d)
%
% Entradas
%   C : caso preparado (Preparar_Caso)
%   d : incerteza (fracao)
%
% Saidas
%   res  : [mlo mhi alo ahi] por barra (nb x 4); NaN se nao certificou
%   ok   : true se alguma caixa inicial foi certificada
%   rmax : raio relativo da caixa certificada (ou o ultimo testado)
%   t    : tempo de execucao (s)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function [res, ok, rmax, t] = Krawczyk_CIM(C, d)

    %% a) Dados
    tic;
    K          = Dados_CIM(C, d);
    m          = K.m;
    nu         = K.nu;
    xs         = K.xs;
    pvix       = K.pvix;
    rmax_lista = [0.002 0.005 0.01 0.015 0.02 0.03 0.04 0.05 0.06 0.08 0.1 0.15 0.2 0.5];
    ok         = false;
    res        = nan(C.nb, 4);


    %% b) Busca da caixa inicial certificada
    for rmax = rmax_lista
        xlo0           = xs - rmax * abs(xs);
        xhi0           = xs + rmax * abs(xs);
        xlo0(2*m+1:nu) = xs(2*m+1:nu) - max(rmax * abs(xs(2*m+1:nu)), 0.05);
        xhi0(2*m+1:nu) = xs(2*m+1:nu) + max(rmax * abs(xs(2*m+1:nu)), 0.05);
        xlo0(m + pvix) = xs(m + pvix) - rmax * abs(xs(m + pvix));
        xhi0(m + pvix) = xs(m + pvix) + rmax * abs(xs(m + pvix));
        [Jl, Jh]       = Jacobiana_CIM(K.Gn, K.Bn, xlo0, xhi0, K.P0, K.Q0, K.alf, pvix, m, nu);
        Cc             = inv((Jl + Jh) / 2);
        Xl             = xlo0;
        Xh             = xhi0;
        certificou     = false;
        dprev          = Inf;
        for it = 1:200
            [Jl, Jh] = Jacobiana_CIM(K.Gn, K.Bn, Xl, Xh, K.P0, K.Q0, K.alf, pvix, m, nu);
            Jc       = (Jl + Jh) / 2;
            Jrd      = (Jh - Jl) / 2;
            Mc       = eye(nu) - Cc * Jc;
            Mr       = abs(Cc) * Jrd;
            xc       = (Xl + Xh) / 2;
            xr       = (Xh - Xl) / 2;
            dc       = xc - xs;
            Kc       = xs + Mc * dc;
            Kr       = abs(Cc) * K.fr + abs(Mc) * xr + Mr * (abs(dc) + xr);
            Kl       = Kc - Kr;
            Kh       = Kc + Kr;
            % certificado: K(X0) contido em X0 (apenas na 1a iteracao)
            if it == 1
                certificou = all(Kl >= Xl - 1e-14) && all(Kh <= Xh + 1e-14);
                if ~certificou
                    break;
                end
            end
            % interseccao e criterio de parada
            Xl   = max(Xl, Kl);
            Xh   = min(Xh, Kh);
            dnew = sum(Xh - Xl);
            if abs(dnew - dprev) / 2 < 1e-9
                break;
            end
            dprev = dnew;
        end
        if certificou
            ok = true;
            break;
        end
    end


    %% c) Saida
    if ok
        res = Caixa_Para_Polar_Res(C, Xl, Xh);
    end
    t = toc;
end
