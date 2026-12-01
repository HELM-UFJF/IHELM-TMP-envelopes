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
% Estudo com geracao distribuida (GD) incerta, cargas incertas e limites de
% reativo dos geradores convencionais (PV -> PQ). Duas GD sao instaladas nas
% duas barras PQ de maior carga dos sistemas de 30 e 57 barras, com fator
% de potencia unitario e potencia nominal igual a 150% da carga local
% (inversao do fluxo local). As cargas variam em +-d (5%) e a GD em +-dG
% (10%). O envelope IHELM/TMP e comparado apenas com o MC adaptativo
% (mesmas regras de comutacao PV -> PQ). Dois carregamentos: nominal e
% 1.3 (com geradores em limite).

%% b) Parametros
clc
clear
close all
warning('off', 'all');
addpath(genpath(pwd));
d        = 0.05;
dG       = 0.10;
frac     = 1.5;
sistemas = {'case30', 'case57'};
fcs      = [1.0 1.3];
nt       = 60;
nvert    = 300;
bloco    = 500;
nmax     = 60000;
tol      = 1e-6;
if ~exist('resultados', 'dir')
    mkdir('resultados');
end



%% ________________________________________________________________________
%%
%%                        2. ESTUDO COM GD E LIMITES
%% ________________________________________________________________________

%% a) Laco de sistemas e carregamentos
linhas = zeros(0, 9);
for is = 1:numel(sistemas)
    for ifc = 1:numel(fcs)
        % caso e escolha das duas barras PQ de maior carga
        C      = Preparar_Caso(sistemas{is}, fcs(ifc));
        [~, o] = sort(real(C.D.Sesp(C.ul)));
        gb     = C.ul(o(1:2));
        C      = Adicionar_GD(C, gb, -frac * real(C.D.Sesp(gb)));
        R      = Envelope_IHELM_TMP_GD_Limites(C, d, dG, nvert, nt, 3);
        M      = MC_Holomorfico_GD_Limites(C, d, dG, bloco, nmax, tol, 3);
        % contencao do MC no hull (|V|, theta e Q gerado)
        viol = max([max(R.mag(:, 1) - M.mag(:, 1)), max(M.mag(:, 2) - R.mag(:, 2)), ...
            max(R.ang(:, 1) - M.ang(:, 1)), max(M.ang(:, 2) - R.ang(:, 2)), ...
            max(R.Qg(:, 1) - M.Qg(:, 1)), max(M.Qg(:, 2) - R.Qg(:, 2))]);
        vsi  = max(100 * (R.mag(:, 2) - R.mag(:, 1)) ./ abs(R.V1));
        linhas = vertcat(linhas, [is, fcs(ifc), vsi, sum(R.tempos), M.N, M.t, ...
            viol < 1e-9, R.excesso, sum(R.ativo0 ~= 0)]);
        fprintf('%s fc=%.1f GD em %d e %d | limites ativos %d | padroes %d | VSImax %.3f%% | hull %.1fs | MC N=%d %.0fs (%d amostras com troca) | contem MC: %d | excesso %.1e\n', ...
            sistemas{is}, fcs(ifc), gb(1), gb(2), sum(R.ativo0 ~= 0), R.nPadroes, vsi, ...
            sum(R.tempos), M.N, M.t, M.trocas, viol < 1e-9, R.excesso);
        % dados por barra para as figuras: bus, |V| nominal, hull, MC,
        % theta nominal, hull, MC (mesmo formato dos demais graficos)
        nb  = C.nb;
        tab = [(1:nb)', abs(R.V1), R.mag, M.mag, angle(R.V1), R.ang, M.ang];
        dlmwrite(sprintf('resultados/gdl_%s_fc%g.csv', sistemas{is}, fcs(ifc)), tab, ...
            'delimiter', ',', 'precision', '%.10g');
        L.R  = R;
        L.M  = M;
        L.gd = gb;
        save(sprintf('resultados/gdl_%s_fc%g.mat', sistemas{is}, fcs(ifc)), 'L');
    end
end
dlmwrite('resultados/tabela_gd_limites.csv', linhas, 'delimiter', ',', 'precision', '%.6g');
