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
% Le os resultados de Main_01 e gera:
%   a) tabela de VSI/AI de cada metodo (carga, sistema, incerteza);
%   b) razao de largura de cada metodo sobre o hull do IHELM/TMP;
%   c) contencao do MC, tempos e numero de amostras do MC;
%   d) dados das figuras de envelope (|V| e theta) para o pgfplots.
% Saida: resultados/tabela_indices.csv e resultados/dados_envelope_*.txt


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
fcs      = [1.0 1.5];
metodos  = {'IHELM/TMP', 'Taylor', 'Krawczyk', 'AA', 'IHELM'};



%% ________________________________________________________________________
%%
%%                          3. TABELA DE INDICES
%% ________________________________________________________________________

linhas = [];
fprintf('\nsistema fc d | metodo | VSImax VSImean | AImin AImean | largura/hull | contem MC\n');
for is = 1:numel(sistemas)
    for ifc = 1:numel(fcs)
        for id = 1:numel(dlista)
            arq = sprintf('resultados/estudo_%s_d%g_fc%g.mat', sistemas{is}, dlista(id), fcs(ifc));
            if ~exist(arq, 'file')
                continue
            end
            load(arq, 'E');
            envs = {E.R.mag, E.comp.Taylor(:, 1:2), E.comp.Krawczyk(:, 1:2), ...
                E.comp.AA(:, 1:2), E.comp.IHELM(:, 1:2)};
            for k = 1:numel(envs)
                S = Indices_Intervalo(E.v0, envs{k}, E.M.mag, E.R.mag);
                fprintf('%s %g %g | %-9s | %8.3f %8.3f | %7.2f %7.2f | %7.2f | %d\n', ...
                    sistemas{is}, fcs(ifc), dlista(id), metodos{k}, S.VSImax, S.VSImean, ...
                    S.AImin, S.AImean, S.razao, S.contemMC);
                linhas = vertcat(linhas, [is, fcs(ifc), dlista(id), k, S.VSImax, S.VSImean, ...
                    S.AImin, S.AImean, S.razao, S.contemMC]);
            end
            fprintf('   tempo IHELM/TMP %.2fs | MC: N=%d, %.0fs | verificacao: excesso %.1e, %d saidas com inversao\n', ...
                E.t1 + sum(E.R.tempos), E.M.N, E.M.t, E.R.excesso, sum(E.R.flips(:) > 0));
        end
    end
end
if ~isempty(linhas)
    dlmwrite('resultados/tabela_indices.csv', linhas, 'precision', '%.6g');
end



%% ________________________________________________________________________
%%
%%        4. DADOS DAS FIGURAS DE ENVELOPE (CARGA NOMINAL, D = 5%)
%% ________________________________________________________________________

for is = 1:numel(sistemas)
    arq = sprintf('resultados/estudo_%s_d%g_fc%g.mat', sistemas{is}, 0.05, 1);
    if ~exist(arq, 'file')
        continue
    end
    load(arq, 'E');
    nb     = numel(E.v0);
    barras = (1:nb)';
    % colunas: barra, MC inf, MC sup, IHELM/TMP inf, IHELM/TMP sup, nominal
    mag = [barras, E.M.mag, E.R.mag, E.v0];
    ang = [barras, E.M.ang, E.R.ang, E.ang0];
    dlmwrite(sprintf('resultados/dados_envelope_mag_%s.txt', sistemas{is}), mag, 'delimiter', ' ', 'precision', '%.8g');
    dlmwrite(sprintf('resultados/dados_envelope_ang_%s.txt', sistemas{is}), ang, 'delimiter', ' ', 'precision', '%.8g');
end
