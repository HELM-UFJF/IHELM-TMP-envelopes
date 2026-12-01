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
% Limites de potencia reativa dos geradores (conversao PV -> PQ) nos
% sistemas de 14, 30, 57 e 118 barras. Compara o hull do IHELM/TMP com
% limites (Envelope_IHELM_TMP_Limites) contra o MC holomorfico adaptativo
% tambem com limites (MC_Holomorfico, usaLimites = true). Sem Newton-Raphson.
%
% Os fatores de carga sao escolhidos para que parte dos geradores atinja o
% limite sem levar o sistema a um ponto de operacao irreal (|V| minimo
% proximo de 0,9 p.u.).
% Saida: resultados/limites_<sistema>_fc<fc>_d<d>.mat e
%        resultados/tabela_limites.csv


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

d        = 0.05;
sistemas = {'case14', 'case30', 'case57', 'case118'};
fcs      = {[1.0 1.1 1.2], [1.0 1.2 1.3], [1.0 1.1 1.3], [1.0 1.3 1.4]};
nt       = 60;
nvert    = 500;
bloco    = 500;
nmax     = 60000;
tol      = 1e-6;
if ~exist('resultados', 'dir')
    mkdir('resultados');
end
linhas = zeros(0, 11);



%% ________________________________________________________________________
%%
%%              3. LACO NOS SISTEMAS E NOS FATORES DE CARGA
%% ________________________________________________________________________

for is = 1:numel(sistemas)
    for ifc = 1:numel(fcs{is})
        fc = fcs{is}(ifc);
        % retomada: pula combinacoes ja salvas
        if exist(sprintf('resultados/limites_%s_fc%g_d%g.mat', sistemas{is}, fc, d), 'file')
            continue
        end
        C  = Preparar_Caso(sistemas{is}, fc);
        % limites ativos no caso nominal
        [~, ~, ativo0] = Resolve_Limites_Q(C.D, C.D.Sesp);
        R              = Envelope_IHELM_TMP_Limites(C, d, nvert, nt, 3);
        M              = MC_Holomorfico(C, d, bloco, nmax, tol, true, 3);
        % contencao do MC no hull (|V| e theta)
        viol = max([max(R.mag(:, 1) - M.mag(:, 1)), max(M.mag(:, 2) - R.mag(:, 2)), ...
            max(R.ang(:, 1) - M.ang(:, 1)), max(M.ang(:, 2) - R.ang(:, 2))]);
        contem = viol < 1e-9;
        % largura relativa do hull (VSI maximo, em %)
        vsi  = max(100 * (R.mag(:, 2) - R.mag(:, 1)) ./ abs(C.V0));
        L.fc = fc;
        L.d  = d;
        L.R  = R;
        L.M  = M;
        arq  = sprintf('resultados/limites_%s_fc%g_d%g.mat', sistemas{is}, fc, d);
        save(arq, 'L');
        linhas = vertcat(linhas, [is, fc, d, nnz(ativo0), vsi, sum(R.tempos), ...
            M.N, M.t, M.trocas, contem, R.excesso]);
        fprintf('%s fc=%.1f d=%g | limites ativos (nominal): %d | VSImax %.3f%% | hull %.1fs | MC N=%d %.0fs | amostras com outro conjunto: %d | contem MC: %d | excesso %.1e\n', ...
            sistemas{is}, fc, d, nnz(ativo0), vsi, sum(R.tempos), M.N, M.t, M.trocas, contem, R.excesso);
    end
end
dlmwrite('resultados/tabela_limites.csv', linhas, 'delimiter', ',', 'precision', '%.6g');
