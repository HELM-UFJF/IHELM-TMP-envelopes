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
% Curva PV intervalar da barra 30 do sistema de 30 barras: as cargas de
% todas as barras PQ sao multiplicadas por um fator lambda de 0,2 a 3,1.
% Para cada lambda: solucao deterministica, hull do IHELM/TMP, MC
% adaptativo, IHELM (emulacao), Taylor e AA (d = 5%).
%
% Saida: resultados/dados_pv30.txt com as colunas
%   lambda, MC inf, MC sup, IHELM inf, IHELM sup, IHELM/TMP inf,
%   IHELM/TMP sup, determinista, Taylor inf, Taylor sup, AA inf, AA sup
% (mesmo formato do arquivo lido pelo pgfplots da figura da curva PV).


%% b) Limpeza de Figuras e Variaveis
clc
clear
close all
warning('off', 'all');
addpath(genpath(pwd));



%% ________________________________________________________________________
%%
%%                            2. CONFIGURACAO
%% ________________________________________________________________________

nome    = 'case30';
barra   = 30;
d       = 0.05;
% Curva ate perto do ponto de maximo carregamento (nariz, lambda ~ 3,3).
% Acima de lambda ~ 3,2 o HELM canonico deixa de convergir de forma
% monotona, portanto a curva termina em 3,1.
% O MC perto do nariz custa cerca de 0,12 s por amostra no Octave
% (ate 60000 amostras por ponto), por isso os pontos acima de 1,2 sao
% espacados. Rode em segundo plano.
lambdas = [0.2:0.1:1.2, 1.6, 2.0, 2.4, 2.8, 3.0, 3.1];
tolMC   = 1e-6;
nmaxMC  = 60000;
if ~exist('resultados', 'dir')
    mkdir('resultados');
end



%% ________________________________________________________________________
%%
%%                           3. LACO EM LAMBDA
%% ________________________________________________________________________

dados = zeros(numel(lambdas), 12);
for k = 1:numel(lambdas)
    C  = Preparar_Caso(nome, lambdas(k));
    R  = Envelope_IHELM_TMP(C, d, 20, 60, 1);
    M  = MC_Holomorfico(C, d, 500, nmaxMC, tolMC, false, 7);
    rT = Taylor_Segunda_Ordem(C, d);
    rA = AA_Araujo(C, d);
    rI = IHELM_Referencia(C, d);
    dados(k, :) = [lambdas(k), M.mag(barra, :), rI(barra, 1:2), R.mag(barra, :), ...
        abs(C.V0(barra)), rT(barra, 1:2), rA(barra, 1:2)];
    fprintf('lambda=%.1f: det %.5f | hull [%.5f %.5f] | MC [%.5f %.5f] (N=%d)\n', ...
        lambdas(k), dados(k, 8), dados(k, 6), dados(k, 7), dados(k, 2), dados(k, 3), M.N);
end
dlmwrite('resultados/dados_pv30.txt', dados, 'delimiter', ' ', 'precision', '%.8g');
