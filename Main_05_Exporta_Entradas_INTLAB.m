%                                                                       JMJ
%
%       "Aquilo que Deus quer para nos e muito mais belo do que tudo
%              que poderiamos pedir com a nossa imaginacao."
%
%                                 Chiara Corbella Petrillo


% ========================================================================
%
%  UNIVERSIDADE FEDERAL DE JUIZ DE FORA (UFJF)
%  PROGRAMA DE POS-GRADUACAO EM ENGENHARIA ELETRICA (PPEE)
%
%  Autor        : Glaucus R. S. Lima
%  Orientadores : Prof. Edimar Jose de Oliveira
%                 Prof. Leonardo W. Oliveira
%
%  Metodo       : IHELM/TMP
%  Titulo proposto (EN):
%    Interval Holomorphic Embedding Load Flow Based on Total Multiplication
%    of Polynomials and Holomorphic Sensitivities (IHELM/TMP)
%  Titulo proposto (PT):
%    Fluxo de Potencia Holomorfico Intervalar Baseado na Multiplicacao Total
%    de Polinomios e em Sensibilidades Holomorficas (IHELM/TMP)
%
% ========================================================================



%% ________________________________________________________________________
%%
%%                        1. INFORMACOES INICIAIS
%% ________________________________________________________________________

%% a) Comentarios Iniciais
% Exporta, para cada sistema, os dados de entrada do IHELM original
% (HPFpq) para serem rodados no MATLAB com o INTLAB: matriz de admitancia,
% injecoes nominais, tensao nominal e a mascara das barras de carga
% incertas. Depois rode intlab/Rodar_IHELM_INTLAB.m (no MATLAB com INTLAB).
%
% Saida: intlab/entrada_<sistema>.mat


%% b) Limpeza de Figuras e Variaveis
clc
clear
close all
warning('off', 'all');
addpath(genpath(pwd));



%% ________________________________________________________________________
%%
%%                             2. EXPORTACAO
%% ________________________________________________________________________

sistemas = {'case14', 'case30', 'case57', 'case118'};
for is = 1:numel(sistemas)
    C       = Preparar_Caso(sistemas{is}, 1.0);
    Ybus    = C.Y;
    Sbus    = C.D.Sesp;
    V0      = C.V0;
    ref     = C.ref;
    mask    = double(C.unc);
    baseMVA = C.D.baseMVA;
    nb      = C.nb;
    save(sprintf('intlab/entrada_%s.mat', sistemas{is}), 'Ybus', 'Sbus', 'V0', ...
        'ref', 'mask', 'baseMVA', 'nb');
end
