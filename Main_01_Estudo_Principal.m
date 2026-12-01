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
% Estudo principal: envelope IHELM/TMP, MC holomorfico adaptativo e
% competidores (Taylor de 2a ordem, Krawczyk, AA, IHELM) nos sistemas de
% 14, 30, 57 e 118 barras, para varias incertezas e cargas.
%
% Modelo: so as cargas PQ sao incertas (lambda em [1-d, 1+d], fator de
% potencia constante); geradores despachados; |V| das barras PV fixo.
% MC: normal truncada em +-3 sigma (sigma = d/3), parada quando a variacao
% do desvio padrao entre verificacoes fica abaixo de 1e-6.
%
% Saida: resultados/estudo_<sistema>_d<d>_fc<fc>.mat
% ATENCAO: a configuracao completa leva horas (o MC adaptativo do 118
% barras exige dezenas de milhares de amostras). Use rapido = true para
% um teste em poucos minutos.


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

rapido = false;
if rapido
    sistemas = {'case14', 'case30'};
    dlista   = 0.05;
    fcs      = 1.0;
    tolMC    = 1e-4;
    nmaxMC   = 3000;
else
    sistemas = {'case14', 'case30', 'case57', 'case118'};
    dlista   = [0.01 0.02 0.03 0.04 0.05];
    fcs      = [1.0 1.5];
    tolMC    = 1e-6;
    nmaxMC   = 60000;
end
blocoMC = 500;
nt      = 60;
nvert   = 20;
if ~exist('resultados', 'dir')
    mkdir('resultados');
end



%% ________________________________________________________________________
%%
%%                           3. LACO PRINCIPAL
%% ________________________________________________________________________

for is = 1:numel(sistemas)
    for ifc = 1:numel(fcs)
        nome = sistemas{is};
        fc   = fcs(ifc);
        % caso nominal (tempo da etapa 1 do metodo)
        tic;
        C  = Preparar_Caso(nome, fc);
        t1 = toc;
        for id = 1:numel(dlista)
            d = dlista(id);
            % retomada: pula combinacoes ja salvas
            arq = sprintf('resultados/estudo_%s_d%g_fc%g.mat', nome, d, fc);
            if exist(arq, 'file')
                continue
            end
            % IHELM/TMP
            R = Envelope_IHELM_TMP(C, d, nvert, nt, 1);
            % MC holomorfico adaptativo (sem limites de reativo)
            M = MC_Holomorfico(C, d, blocoMC, nmaxMC, tolMC, false, 7);
            % competidores
            [rT, tT]         = Taylor_Segunda_Ordem(C, d);
            [rK, okK, ~, tK] = Krawczyk_CIM(C, d);
            [rA, tA]         = AA_Araujo(C, d);
            [rI, ~, okI, tI] = IHELM_Referencia(C, d);
            % armazenamento
            E.nome  = nome;
            E.d     = d;
            E.fc    = fc;
            E.v0    = abs(C.V0);
            E.ang0  = angle(C.V0);
            E.R     = R;
            E.M     = M;
            E.t1    = t1;
            E.comp  = struct('Taylor', rT, 'Krawczyk', rK, 'AA', rA, 'IHELM', rI);
            E.tcomp = struct('Taylor', tT, 'Krawczyk', tK, 'AA', tA, 'IHELM', tI);
            E.ok    = struct('Krawczyk', okK, 'IHELM', okI);
            arq     = sprintf('resultados/estudo_%s_d%g_fc%g.mat', nome, d, fc);
            save(arq, 'E');
            fprintf('%s fc=%g d=%g: IHELM/TMP %.2fs | MC N=%d %.0fs | arquivo %s\n', ...
                nome, fc, d, t1 + sum(R.tempos), M.N, M.t, arq);
        end
    end
end
