%% Envelope_IHELM_TMP_Limites.m
% Envelope intervalar holomorfico (IHELM/TMP) com limites de potencia
% reativa dos geradores (PV -> PQ). Mesmo principio dos cantos do
% Envelope_IHELM_TMP, mas cada solucao de canto e obtida com o laco de
% comutacao de Resolve_Limites_Q e as saidas incluem o reativo gerado.
%
% Implementacao: caso particular de Envelope_IHELM_TMP_GD_Limites (sem GD),
% que inclui o refinamento dos padroes de sinal nos cantos que mudam o
% conjunto ativo.
%
% Os padroes de sinal usam as sensibilidades de |V|, de theta e do Q
% gerado (derivada holomorfica na configuracao nominal de limites). O hull
% e a uniao dos pontos de canto (todos sao solucoes validas). Verificacao a
% posteriori por vertices aleatorios.
%
% O limite de Q da barra de referencia nao e imposto (apenas informado).
%
%   R = Envelope_IHELM_TMP_Limites(C, d, nvert, nt, semente)
%
% Entradas
%   C       : caso preparado (Preparar_Caso) com Qmin/Qmax em C.D
%   d       : incerteza (fracao)
%   nvert   : numero de vertices aleatorios de verificacao
%   nt      : numero de termos da serie das derivadas
%   semente : semente do gerador aleatorio
%
% Saida (campos de R)
%   V1       : solucao nominal com limites
%   mag, ang : envelope de |V| e theta (nb x 2)
%   Qg       : envelope do reativo gerado (ref e PV) (ng x 2)
%   barrasQg : numeros das barras de geracao
%   ativo0   : barras em limite no caso nominal (+1 Qmax, -1 Qmin)
%   nPadroes, nSolucoes, nTrocas : estatisticas dos cantos
%   excesso  : maior excesso de um vertice fora do hull
%   tempos   : [t_nominal+cantos t_vertices] em s
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function R = Envelope_IHELM_TMP_Limites(C, d, nvert, nt, semente)

    %% a) Caso particular do envelope com GD: sem GD incerta (dG = 0)
    R = Envelope_IHELM_TMP_GD_Limites(C, d, 0, nvert, nt, semente);
end
