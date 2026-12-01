% JMJ
% "Pelo menos tente, nunca desista." (Chiara Corbella Petrillo)
%% Main_09_Consolida_Tabelas.m
% Consolida em arquivos CSV os resultados salvos em resultados/*.mat:
%   tabela_limites_todos.csv : estudo de limites de reativo (14/30/57/118)
%   tabela_6barras.csv       : estudo do 6 barras com limites
%   tabela_gd_todos.csv      : estudo com GD e limites (30 e 57 barras)
% Permite refazer as tabelas mesmo quando as rodadas foram retomadas.
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)

clear; clc;
addpath(genpath(pwd));

%% a) Limites de Reativo nos Sistemas IEEE
sistemas = {'case14', 'case30', 'case57', 'case118'};
linhas   = zeros(0, 12);
for is = 1:numel(sistemas)
    arqs = dir(sprintf('resultados/limites_%s_fc*_d*.mat', sistemas{is}));
    for k = 1:numel(arqs)
        S = load(fullfile('resultados', arqs(k).name));
        L = S.L;
        C = Preparar_Caso(sistemas{is}, L.fc);
        vsi = max(100 * (L.R.mag(:, 2) - L.R.mag(:, 1)) ./ abs(C.V0));
        viol = max([max(L.R.mag(:, 1) - L.M.mag(:, 1)), max(L.M.mag(:, 2) - L.R.mag(:, 2)), ...
            max(L.R.ang(:, 1) - L.M.ang(:, 1)), max(L.M.ang(:, 2) - L.R.ang(:, 2))]);
        linhas = vertcat(linhas, [is, L.fc, L.d, nnz(L.R.ativo0), L.R.nPadroes, vsi, ...
            sum(L.R.tempos), L.M.N, L.M.t, L.M.trocas, viol < 1e-9, L.R.excesso]);
    end
end
[~, ord] = sortrows(linhas(:, 1:2));
linhas   = linhas(ord, :);
dlmwrite('resultados/tabela_limites_todos.csv', linhas, 'delimiter', ',', 'precision', '%.6g');
disp(linhas);

%% b) CSV por Barra do Estudo Principal (d = 5%)
% real_<sis>_d0.05<suf>.csv : barra, |V0|, hull |V| (2), MC |V| (2), th0,
%                             hull theta (2), MC theta (2)
% ref_<sis>_d0.05<suf>.csv  : barra, Taylor |V| (2), Taylor theta (2),
%                             Krawczyk (4), AA |V| (2), AA theta (2),
%                             IHELM |V| (2), IHELM theta (2)
if ~exist('resultados/csv', 'dir')
    mkdir('resultados/csv');
end
sufixos = {'', '_fc1.5'};
fcs_est = [1, 1.5];
for is = 1:numel(sistemas)
    for k = 1:2
        arq = sprintf('resultados/estudo_%s_d0.05_fc%g.mat', sistemas{is}, fcs_est(k));
        if ~exist(arq, 'file')
            continue
        end
        S  = load(arq);
        E  = S.E;
        nb = numel(E.v0);
        b  = (1:nb)';
        A  = [b, E.v0(:), E.R.mag, E.M.mag, E.ang0(:), E.R.ang, E.M.ang];
        T  = E.comp.Taylor;
        K  = E.comp.Krawczyk;
        AA = E.comp.AA;
        I  = E.comp.IHELM;
        B  = [b, T(:, 1:2), T(:, 3:4), K, AA(:, 1:2), AA(:, 3:4), I(:, 1:2), I(:, 3:4)];
        dlmwrite(sprintf('resultados/csv/real_%s_d0.05%s.csv', sistemas{is}, sufixos{k}), A, 'precision', '%.10g');
        dlmwrite(sprintf('resultados/csv/ref_%s_d0.05%s.csv', sistemas{is}, sufixos{k}), B, 'precision', '%.10g');
    end
end

%% c) Tempos, Amostras do MC e Verificacao do Estudo Principal
% colunas: sistema, fc, d, tempo IHELM/TMP, tempo MC, N do MC, excesso,
% saidas com inversao de sinal, padroes de sinal, fallback (MC)
tem = zeros(0, 10);
for is = 1:numel(sistemas)
    for fc = [1, 1.5]
        for d = [0.01, 0.02, 0.03, 0.04, 0.05]
            arq = sprintf('resultados/estudo_%s_d%g_fc%g.mat', sistemas{is}, d, fc);
            if ~exist(arq, 'file')
                continue
            end
            S = load(arq);
            E = S.E;
            fb = 0;
            if isfield(E.M, 'fallback')
                fb = E.M.fallback;
            end
            tem = vertcat(tem, [is, fc, d, E.t1 + sum(E.R.tempos), E.M.t, E.M.N, E.R.excesso, ...
                sum(E.R.flips(:) > 0), E.R.nPadroes, fb(1)]);
        end
    end
end
dlmwrite('resultados/tabela_tempos.csv', tem, 'precision', '%.6g');
