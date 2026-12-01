%% Rodar_IHELM_INTLAB.m
% Roda o IHELM ORIGINAL (HPFpq, com a incerteza so nas cargas) com o
% INTLAB nas mesmas entradas dos demais metodos e grava os intervalos de
% |V| e theta no formato [mlo mhi alo ahi] (um arquivo por sistema e d).
% Execute no MATLAB com o INTLAB instalado e iniciado (startintlab), com
% esta pasta e a pasta funcoes (Caixa_Polar.m) e nucleo (pade.m) no path.
%
% Saida: intlab/ihelm_intlab_<sistema>_d<d>.csv
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
%% 1. Configuracao
clc
clear
sistemas = {'case14', 'case30', 'case57', 'case118'};
dlista   = [0.01 0.02 0.03 0.04 0.05];
tol      = 1e-6;
controle = 0;
addpath(fullfile(pwd, '..', 'funcoes'));
addpath(fullfile(pwd, '..', 'nucleo'));
%% 2. Laco
for is = 1:numel(sistemas)
    load(sprintf('entrada_%s.mat', sistemas{is}));
    for id = 1:numel(dlista)
        d = dlista(id);
        % dados minimos de barra exigidos pelo HPFpq (tensao da referencia)
        bus       = zeros(nb, 8);
        bus(:, 8) = abs(V0);
        gen       = [];
        % IHELM original (incerteza so nas cargas)
        [~, ~, ~, ~, ~, vmin, vmax] = HPFpq_cargas(Ybus, Sbus, V0, ref, tol, ...
            1 - d, 1 + d, bus, 1, baseMVA, gen, controle, mask);
        % caixa retangular (o pade do pacote devolve o conjugado)
        vlo              = conj(mid(vmin));
        vhi              = conj(mid(vmax));
        rlo              = min(real(vlo), real(vhi));
        rhi              = max(real(vlo), real(vhi));
        ilo              = min(imag(vlo), imag(vhi));
        ihi              = max(imag(vlo), imag(vhi));
        [ml, mh, al, ah] = Caixa_Polar(rlo, rhi, ilo, ihi);
        dlmwrite(sprintf('ihelm_intlab_%s_d%g.csv', sistemas{is}, d), ...
            [ml mh al ah], 'precision', '%.10g');
    end
end
