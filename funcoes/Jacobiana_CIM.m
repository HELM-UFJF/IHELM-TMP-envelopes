%% Jacobiana_CIM.m
% Jacobiana intervalar das equacoes de injecao de corrente em coordenadas
% retangulares (Current Injection Method, CIM) sobre uma caixa X. Usada
% pelo Krawczyk e pela AA (Pereira et al.; Araujo e Da Costa).
%
% Variaveis: x = [Vr; Vm; Q_PV] (Vr, Vm: partes real e imaginaria da
% tensao das barras nao referencia; Q_PV: reativo das barras PV).
%
%   [Jl, Jh] = Jacobiana_CIM(Gn, Bn, Xl, Xh, P0, Q0, alf, pvix, m, nu)
%
% Entradas
%   Gn, Bn : submatrizes (nao ref) de condutancia e susceptancia
%   Xl, Xh : limites inferior/superior da caixa (nu x 1)
%   P0, Q0 : potencias nominais (injecao) das barras nao ref (m x 1)
%   alf    : incerteza relativa de cada barra (m x 1; 0 se nao incerta)
%   pvix   : posicoes das barras PV dentro das nao ref
%   m, nu  : numero de barras nao ref e de variaveis
%
% Saidas : limites inferior e superior da Jacobiana (nu x nu)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function [Jl, Jh] = Jacobiana_CIM(Gn, Bn, Xl, Xh, P0, Q0, alf, pvix, m, nu)

    %% a) Intervalos de tensao e de potencia
    Vr = iv(Xl(1:m), Xh(1:m));
    Vm = iv(Xl(m+1:2*m), Xh(m+1:2*m));
    Pl = P0 - alf .* abs(P0);
    Ph = P0 + alf .* abs(P0);
    Pi = iv(Pl, Ph);
    Ql = Q0 - alf .* abs(Q0);
    Qh = Q0 + alf .* abs(Q0);
    q  = iv(Ql, Qh);
    if ~isempty(pvix)
        ql       = Ql;
        qh       = Qh;
        ql(pvix) = Xl(2*m+1:nu);
        qh(pvix) = Xh(2*m+1:nu);
        q        = iv(ql, qh);
    end


    %% b) Termos diagonais
    Dd = sqr(Vr) + sqr(Vm);
    D2 = sqr(Dd);
    a  = (Pi .* (sqr(Vm) - sqr(Vr)) - 2 * (q .* Vr .* Vm)) ./ D2;
    b  = (q .* (sqr(Vr) - sqr(Vm)) - 2 * (Pi .* Vr .* Vm)) ./ D2;
    al = inf(a);
    ah = sup(a);
    bl = inf(b);
    bh = sup(b);


    %% c) Blocos constantes
    Jl         = zeros(nu, nu);
    Jh         = zeros(nu, nu);
    I1         = 1:m;
    I2         = m+1:2*m;
    Jl(I1, I1) = -Gn;
    Jh(I1, I1) = -Gn;
    Jl(I1, I2) = Bn;
    Jh(I1, I2) = Bn;
    Jl(I2, I1) = -Bn;
    Jh(I2, I1) = -Bn;
    Jl(I2, I2) = -Gn;
    Jh(I2, I2) = -Gn;


    %% d) Diagonais dependentes da carga
    for k = 1:m
        Jl(k, k)     = Jl(k, k) + al(k);
        Jh(k, k)     = Jh(k, k) + ah(k);
        Jl(k, m+k)   = Jl(k, m+k) + bl(k);
        Jh(k, m+k)   = Jh(k, m+k) + bh(k);
        Jl(m+k, k)   = Jl(m+k, k) + bl(k);
        Jh(m+k, k)   = Jh(m+k, k) + bh(k);
        Jl(m+k, m+k) = Jl(m+k, m+k) - ah(k);
        Jh(m+k, m+k) = Jh(m+k, m+k) - al(k);
    end


    %% e) Colunas e linhas das barras PV (reativo como variavel)
    npv = numel(pvix);
    c1l = inf(Vm ./ Dd);
    c1h = sup(Vm ./ Dd);
    c2l = inf(-(Vr ./ Dd));
    c2h = sup(-(Vr ./ Dd));
    hrl = -2 * Xh(1:m);
    hrh = -2 * Xl(1:m);
    hml = -2 * Xh(m+1:2*m);
    hmh = -2 * Xl(m+1:2*m);
    for j = 1:npv
        k              = pvix(j);
        Jl(k, 2*m+j)   = c1l(k);
        Jh(k, 2*m+j)   = c1h(k);
        Jl(m+k, 2*m+j) = c2l(k);
        Jh(m+k, 2*m+j) = c2h(k);
        Jl(2*m+j, k)   = hrl(k);
        Jh(2*m+j, k)   = hrh(k);
        Jl(2*m+j, m+k) = hml(k);
        Jh(2*m+j, m+k) = hmh(k);
    end
end
