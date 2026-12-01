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
% Compara o IHELM ORIGINAL (rodado no INTLAB por intlab/Rodar_IHELM_INTLAB.m)
% com o IHELM/TMP e o MC. Le intlab/ihelm_intlab_<sistema>_d<d>.csv e os
% resultados de Main_01 (carga nominal) e imprime VSI, AI, razao de
% largura e contencao do MC.


%% b) Limpeza de Figuras e Variaveis
clc
clear
close all
addpath(genpath(pwd));



%% ________________________________________________________________________
%%
%%                            2. CONFIGURACAO
%% ________________________________________________________________________

sistemas = {'case14', 'case30', 'case57', 'case118'};
dlista   = [0.01 0.02 0.03 0.04 0.05];



%% ________________________________________________________________________
%%
%%                             3. COMPARACAO
%% ________________________________________________________________________

fprintf('sistema d | VSImax AImin largura/hull | contem MC\n');
for is = 1:numel(sistemas)
    for id = 1:numel(dlista)
        arqE = sprintf('resultados/estudo_%s_d%g_fc1.mat', sistemas{is}, dlista(id));
        arqI = sprintf('intlab/ihelm_intlab_%s_d%g.csv', sistemas{is}, dlista(id));
        if ~exist(arqE, 'file') || ~exist(arqI, 'file')
            continue
        end
        load(arqE, 'E');
        ri = dlmread(arqI);
        S  = Indices_Intervalo(E.v0, ri(:, 1:2), E.M.mag, E.R.mag);
        fprintf('%s %g | %8.3f %7.2f %7.2f | %d\n', sistemas{is}, dlista(id), ...
            S.VSImax, S.AImin, S.razao, S.contemMC);
    end
end
