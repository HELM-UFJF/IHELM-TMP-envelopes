%% Jacobiana_Retangular.m
% Jacobiana das equacoes de potencia em coordenadas retangulares, com as
% barras PV substituindo a equacao de Q pela de modulo de tensao. Usada
% apenas na verificacao a posteriori dos sinais de sensibilidade e no
% Taylor de 2a ordem (nao e usada para resolver o fluxo de potencia).
%
%   J = Jacobiana_Retangular(Gm, Bm, r, i, ePV)
%
% Entradas
%   Gm, Bm : partes real e imaginaria da matriz de admitancia (nb x nb)
%   r, i   : partes real e imaginaria da tensao (nb x 1)
%   ePV    : vetor logico das barras PV
%
% Saida
%   J      : Jacobiana (2nb x 2nb), linhas [P; Q], colunas [r; i]
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function J = Jacobiana_Retangular(Gm, Bm, r, i, ePV)

    %% a) Termos auxiliares
    a = Gm * r - Bm * i;
    b = Bm * r + Gm * i;


    %% b) Derivadas de P e Q
    dPr = diag(a) + diag(r) * Gm + diag(i) * Bm;
    dPi = diag(b) - diag(r) * Bm + diag(i) * Gm;
    dQr = -diag(b) + diag(i) * Gm - diag(r) * Bm;
    dQi = diag(a) - diag(i) * Bm - diag(r) * Gm;


    %% c) Barras PV: equacao de modulo de tensao
    for k = find(ePV(:))'
        dQr(k, :) = 0;
        dQi(k, :) = 0;
        dQr(k, k) = 2 * r(k);
        dQi(k, k) = 2 * i(k);
    end


    %% d) Montagem
    J = vertcat([dPr, dPi], [dQr, dQi]);
end
