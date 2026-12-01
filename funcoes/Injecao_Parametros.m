%% Injecao_Parametros.m
% Injecao liquida especificada para um vetor de parametros p (nominal 1):
% a barra barras(j) recebe a parcela (p_j - 1) * dirs(j). Cargas e geracao
% distribuida de uma mesma barra sao parametros distintos.
%
%   Sv = Injecao_Parametros(Sbase, barras, dirs, p)
%
% Entradas
%   Sbase  : injecao liquida nominal (nb x 1, complexa, p.u.)
%   barras : barra de cada parametro (np x 1)
%   dirs   : direcao (injecao nominal) de cada parametro (np x 1, complexa)
%   p      : valores dos parametros (np x 1)
%
% Saida
%   Sv     : injecao liquida da amostra (nb x 1)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function Sv = Injecao_Parametros(Sbase, barras, dirs, p)

    %% a) Soma das parcelas
    Sv = Sbase;
    for j = 1:numel(barras)
        Sv(barras(j)) = Sv(barras(j)) + (p(j) - 1) * dirs(j);
    end
end
