%% Adicionar_GD.m
% Insere geracao distribuida (GD) em barras de carga (PQ) de um caso
% preparado. A GD injeta potencia ativa (e, opcionalmente, reativa) fixa no
% caso nominal e passa a ser um parametro incerto independente da carga da
% mesma barra.
%
%   C = Adicionar_GD(C, barras, Pgd, Qgd)
%
% Entradas
%   C      : caso preparado (Preparar_Caso)
%   barras : barras PQ que recebem GD (ng x 1)
%   Pgd    : potencia ativa nominal da GD (ng x 1, p.u.)
%   Qgd    : (opcional) potencia reativa da GD (p.u.); padrao: fator de
%            potencia unitario
%
% Saida
%   C      : caso com injecao liquida atualizada, solucao nominal
%            recalculada e os campos C.gd (barras), C.Sgd (parcela da GD) e
%            C.Scarga (parcela da carga, injecao liquida sem a GD)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function C = Adicionar_GD(C, barras, Pgd, Qgd)
    if nargin < 4
        Qgd = zeros(size(Pgd));
    end


    %% a) Parcelas de carga e de geracao
    barras = barras(:);
    Scarga = C.D.Sesp;
    Sgd    = zeros(C.nb, 1);
    if any(~ismember(barras, C.ul))
        error('Adicionar_GD: a GD deve ficar em barra PQ de carga.');
    end
    Sgd(barras) = Pgd(:) + 1j * Qgd(:);


    %% b) Injecao liquida e solucao nominal
    C.D.Sesp = Scarga + Sgd;
    C.V0     = Resolve_HELM(C.D, C.D.Sesp);
    C.S0     = C.V0 .* conj(C.Y * C.V0);


    %% c) Saida
    C.gd     = barras;
    C.Sgd    = Sgd;
    C.Scarga = Scarga;
end
