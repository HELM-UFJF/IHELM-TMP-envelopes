%% Resolve_NR.m
% Newton-Raphson usado APENAS como teste de sanidade do HELM (nunca no
% metodo proposto, no MC ou nos vertices).
%
%   V = Resolve_NR(D, Sesp, Vini)
%
% Entradas
%   D    : dados do caso (Prepara_dados)
%   Sesp : injecao liquida especificada (nb x 1, complexa, p.u.)
%   Vini : estimativa inicial (nb x 1)
%
% Saida
%   V    : tensoes complexas (nb x 1)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function V = Resolve_NR(D, Sesp, Vini)

    %% a) Dados auxiliares
    D.Sesp = Sesp;
    F      = struct('ativo', false, 'K', zeros(D.nb, 1));
    bat    = struct('barra', {}, 'modo', {});


    %% b) Newton-Raphson
    V = NRF_Nucleo(D, F, bat, 1e-12, 40, Vini);
end
