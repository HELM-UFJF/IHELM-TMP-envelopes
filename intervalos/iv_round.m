%% iv_round.m
% Controle do arredondamento externo da biblioteca intervalar.
% iv_round(true)  : liga o arredondamento externo (padrao)
% iv_round(false) : desliga (usado so nos testes com resultado exato)
% iv_round()      : apenas consulta o estado atual
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function s = iv_round(novo)
    persistent estado
    if isempty(estado)
        estado = true;
    end
    if nargin > 0
        estado = logical(novo);
    end
    s = estado;
end
