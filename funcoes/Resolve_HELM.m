%% Resolve_HELM.m
% Resolve o fluxo de potencia pelo HELM/TMP: germe branco, matriz constante,
% recursao TMP (multiplicacao total de polinomios) para o inverso da tensao
% das barras PQ, convolucao nas barras PV e aproximantes de Wynn nas somas
% parciais. Nenhuma iteracao de Newton.
%
%   V = Resolve_HELM(D, Sesp, canonico)
%
% Entradas
%   D    : dados do caso (Prepara_dados)
%   Sesp : injecao liquida especificada (nb x 1, complexa, p.u.)
%   canonico : (opcional) true usa a convolucao em todas as barras (HELM
%              canonico) em vez da TMP nas barras PQ
%
% Saida
%   V    : tensoes complexas (nb x 1)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function V = Resolve_HELM(D, Sesp, canonico)

    %% a) Dados auxiliares
    global NFALLBACK
    if isempty(NFALLBACK)
        NFALLBACK = 0;
    end
    if nargin < 3
        canonico = false;
    end
    D.Sesp = Sesp;
    F      = struct('ativo', false, 'K', zeros(D.nb, 1));
    bat    = struct('barra', {}, 'modo', {});
    usaTMP = ~canonico && (~isfield(D, 'tmp') || D.tmp);


    %% b) HELM/TMP; se a serie TMP nao atinge o criterio de parada, repete
    % com a convolucao canonica
    D.tmp = usaTMP;
    [V, ~, info] = HELMF_Nucleo(D, F, bat, 1e-12, 300, 15);
    if usaTMP && ~info.conv
        D.tmp        = false;
        [V, ~, info] = HELMF_Nucleo(D, F, bat, 1e-12, 300, 15);
        NFALLBACK    = NFALLBACK + 1;
    end
end
