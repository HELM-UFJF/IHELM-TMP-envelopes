%% Caixa_Polar.m
% Converte caixas retangulares [rlo,rhi] x [ilo,ihi] da tensao em
% intervalos de modulo e de angulo (aritmetica intervalar), como fazem os
% metodos de referencia que trabalham em coordenadas retangulares.
%
%   [ml, mh, al, ah] = Caixa_Polar(rlo, rhi, ilo, ihi)
%
% Entradas : limites inferior/superior das partes real e imaginaria
% Saidas   : limites inferior/superior de |V| e de theta
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function [ml, mh, al, ah] = Caixa_Polar(rlo, rhi, ilo, ihi)

    %% a) Modulo
    dx = max(max(rlo, 0), max(-rhi, 0));
    dy = max(max(ilo, 0), max(-ihi, 0));
    ml = sqrt(dx.^2 + dy.^2);
    mh = sqrt(max(abs(rlo), abs(rhi)).^2 + max(abs(ilo), abs(ihi)).^2);


    %% b) Angulo (extremos nos quatro vertices da caixa)
    a1 = atan2(ilo, rlo);
    a2 = atan2(ilo, rhi);
    a3 = atan2(ihi, rlo);
    a4 = atan2(ihi, rhi);
    al = min(min(a1, a2), min(a3, a4));
    ah = max(max(a1, a2), max(a3, a4));
end
