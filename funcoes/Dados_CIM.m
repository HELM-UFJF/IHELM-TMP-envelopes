%% Dados_CIM.m
% Dados comuns do Krawczyk e da AA na formulacao de injecao de corrente
% retangular (CIM). Variaveis x = [Vr; Vm; Q_PV].
%
%   K = Dados_CIM(C, d)
%
% Entradas
%   C : caso preparado (Preparar_Caso)
%   d : incerteza (fracao)
%
% Saida (campos de K)
%   Gn, Bn : submatrizes (nao ref) de condutancia e susceptancia
%   P0, Q0 : potencias nominais das barras nao ref
%   alf    : incerteza relativa por barra (d nas barras incertas)
%   pvix   : posicoes das barras PV dentro das nao ref
%   xs     : ponto nominal [Vr; Vm; Q_PV]
%   fr     : raio do residuo de corrente (incerteza das cargas)
%   m, nu  : numero de barras nao ref e de variaveis
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function K = Dados_CIM(C, d)

    %% a) Dados
    nr  = C.nr;
    m   = C.m;
    pv  = C.pv;
    ul  = C.ul;
    V0  = C.V0;
    S0  = C.S0;
    Gm  = real(C.Y);
    Bm  = imag(C.Y);
    npv = numel(pv);
    nu  = 2*m + npv;
    pos = zeros(numel(ul), 1);
    for j = 1:numel(ul)
        pos(j) = find(nr == ul(j));
    end
    pvix = zeros(npv, 1);
    for j = 1:npv
        pvix(j) = find(nr == pv(j));
    end


    %% b) Ponto nominal e potencias
    Vr0      = real(V0(nr));
    Vm0      = imag(V0(nr));
    P0       = real(S0(nr));
    Q0       = imag(S0(nr));
    xs       = vertcat(Vr0, Vm0, imag(S0(pv)));
    alf      = zeros(m, 1);
    alf(pos) = d;


    %% c) Residuo intervalar em x* (centro 0, raio pela incerteza de P e Q)
    Dm          = Vr0.^2 + Vm0.^2;
    fr          = zeros(nu, 1);
    fr(1:m)     = (alf .* abs(P0) .* abs(Vr0) + alf .* abs(Q0) .* abs(Vm0)) ./ Dm;
    fr(m+1:2*m) = (alf .* abs(P0) .* abs(Vm0) + alf .* abs(Q0) .* abs(Vr0)) ./ Dm;


    %% d) Saida
    K.Gn   = Gm(nr, nr);
    K.Bn   = Bm(nr, nr);
    K.P0   = P0;
    K.Q0   = Q0;
    K.alf  = alf;
    K.pvix = pvix;
    K.xs   = xs;
    K.fr   = fr;
    K.m    = m;
    K.nu   = nu;
end
