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
% Teste rapido da instalacao: roda todos os metodos no sistema de 14 barras
% (d = 5%) e confere o HELM contra o Newton-Raphson (so sanidade).
%
% Resultado esperado (carga nominal, d = 5%): VSI maximo do IHELM/TMP de
% aproximadamente 0,53%; Taylor 1,64; AA 1,88; IHELM (emulacao) 1,39.


%% b) Limpeza de Figuras e Variaveis
clc
clear
close all
warning('off', 'all');
addpath(genpath(pwd));



%% ________________________________________________________________________
%%
%%                          2. CASO E PARAMETROS
%% ________________________________________________________________________

nome = 'case14';
d    = 0.05;
C    = Preparar_Caso(nome, 1.0);



%% ________________________________________________________________________
%%
%%     3. SANIDADE: HELM CONTRA NEWTON-RAPHSON EM 5 AMOSTRAS DE CARGA
%% ________________________________________________________________________

rng(1);
dsan = 0;
for t = 1:5
    l       = ones(C.nb, 1);
    l(C.ul) = (1 - d) + 2 * d * rand(C.mu, 1);
    Vh      = Resolve_HELM(C.D, C.D.Sesp .* l);
    Vn      = Resolve_NR(C.D, C.D.Sesp .* l, C.V0);
    dsan    = max(dsan, max(abs(Vh - Vn)));
end
fprintf('Sanidade HELM x NR (5 amostras): %.2e\n', dsan);



%% ________________________________________________________________________
%%
%%                               4. METODOS
%% ________________________________________________________________________

R                = Envelope_IHELM_TMP(C, d, 20, 60, 1);
[rT, tT]         = Taylor_Segunda_Ordem(C, d);
[rK, okK, ~, tK] = Krawczyk_CIM(C, d);
[rA, tA]         = AA_Araujo(C, d);
[rI, ~, ~, tI]   = IHELM_Referencia(C, d);



%% ________________________________________________________________________
%%
%%                               5. RESUMO
%% ________________________________________________________________________

v0  = abs(C.V0);
vsi = @(env) max((env(:, 2) - env(:, 1)) ./ v0 * 100);
fprintf('VSI maximo (%%): IHELM/TMP %.3f | Taylor %.3f | AA %.3f | IHELM %.3f\n', ...
    vsi(R.mag), vsi(rT(:, 1:2)), vsi(rA(:, 1:2)), vsi(rI(:, 1:2)));
fprintf('Krawczyk certificou: %d\n', okK);
fprintf('Tempos (s): IHELM/TMP %.2f | Taylor %.2f | Krawczyk %.2f | AA %.2f | IHELM %.2f\n', ...
    sum(R.tempos), tT, tK, tA, tI);
