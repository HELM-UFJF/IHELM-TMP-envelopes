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
% Limites de potencia reativa no sistema de 6 barras do artigo IHELM
% (EPSR 226, 2024; Tabelas 4 e 5): envelope IHELM/TMP com limites de Q
% (PV -> PQ) comparado com o MC holomorfico com os mesmos limites. Cargas
% ja em escala (fc = 1,0 e 1,1, onde o efeito do limite aparece).
%
% Modelo: cargas PQ incertas (+-d); geracao despachada. O limite de Q do
% slack nao e imposto (so informado).
% Saida: resultados/limites_<fc>_d<d>.mat e tabelas na tela.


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

nome   = 'case6_ql';
fcs    = [0.1 1.0 1.1];
dlista = [0.01 0.02 0.03 0.04 0.05];
nt     = 60;
nvert  = 500;
bloco  = 500;
nmax   = 200000;
tol    = 1e-6;
if ~exist('resultados', 'dir')
    mkdir('resultados');
end



%% ________________________________________________________________________
%%
%%                                3. LACO
%% ________________________________________________________________________

for ifc = 1:numel(fcs)
    C = Preparar_Caso(nome, fcs(ifc));
    for id = 1:numel(dlista)
        d    = dlista(id);
        R    = Envelope_IHELM_TMP_Limites(C, d, nvert, nt, 3);
        M    = MC_Holomorfico(C, d, bloco, nmax, tol, true, 3);
        L.fc = fcs(ifc);
        L.d  = d;
        L.R  = R;
        L.M  = M;
        arq  = sprintf('resultados/limites_fc%g_d%g.mat', fcs(ifc), d);
        save(arq, 'L');
        % tabela do reativo gerado (p.u.)
        fprintf('\nfc=%g d=%g | hull: %.2fs, MC: N=%d %.0fs | excesso de vertices %.1e | amostras com outro conjunto: %d\n', ...
            fcs(ifc), d, sum(R.tempos), M.N, M.t, R.excesso, M.trocas);
        fprintf('barra | Qg hull (inf sup) | Qg MC (inf sup) | Qmin Qmax\n');
        mpc = feval(nome);
        for k = 1:numel(R.barrasQg)
            b   = R.barrasQg(k);
            lin = find(mpc.gen(:, 1) == b);
            qmx = mpc.gen(lin, 4) / mpc.baseMVA;
            qmn = mpc.gen(lin, 5) / mpc.baseMVA;
            fprintf('%5d | %8.4f %8.4f | %8.4f %8.4f | %6.2f %6.2f\n', b, R.Qg(k, 1), ...
                R.Qg(k, 2), M.Qg(k, 1), M.Qg(k, 2), qmn, qmx);
        end
        fprintf('barra | |V| hull (inf sup) | |V| MC (inf sup)\n');
        for b = 1:C.nb
            fprintf('%5d | %8.4f %8.4f | %8.4f %8.4f\n', b, R.mag(b, 1), R.mag(b, 2), ...
                M.mag(b, 1), M.mag(b, 2));
        end
        viol = max([max(R.mag(:, 1) - M.mag(:, 1)), max(M.mag(:, 2) - R.mag(:, 2)), ...
            max(R.ang(:, 1) - M.ang(:, 1)), max(M.ang(:, 2) - R.ang(:, 2))]);
        fprintf('O hull contem o MC (|V| e theta): %d\n', viol < 1e-9);
    end
end
