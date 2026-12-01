%% Indices_Intervalo.m
% Indices de sensibilidade (VSI) e de acomodacao (AI) de um envelope, e
% comparacao com o MC e com o envelope de referencia (hull do IHELM/TMP).
%
%   VSI = largura do intervalo / |V| nominal * 100   (por barra, %)
%   AI  = largura do MC / largura do envelope * 100  (por barra, %)
%   razao = largura do envelope / largura do hull do IHELM/TMP
%
% So entram nas estatisticas as barras com largura do hull maior que 1e-9
% (exclui referencia e barras PV no caso de |V|).
%
%   S = Indices_Intervalo(v0, env, mc, hull)
%
% Entradas
%   v0   : valor nominal (nb x 1)
%   env  : envelope [lo hi] do metodo avaliado (nb x 2)
%   mc   : envelope [lo hi] do MC (nb x 2)
%   hull : envelope [lo hi] do IHELM/TMP (nb x 2)
%
% Saida (campos de S)
%   VSImax, VSImean, AImin, AImean : indices (%)
%   razao      : media de largura(env)/largura(hull)
%   contemMC   : true se o envelope contem o MC em todas as barras
%   excessoMC  : maior parte do MC fora do envelope
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function S = Indices_Intervalo(v0, env, mc, hull)

    %% a) Barras consideradas
    wh = hull(:, 2) - hull(:, 1);
    k  = wh > 1e-9;
    we = env(:, 2) - env(:, 1);
    wm = mc(:, 2) - mc(:, 1);


    %% b) Indices
    if any(~isfinite(env(:)))
        S.VSImax    = NaN;
        S.VSImean   = NaN;
        S.AImin     = NaN;
        S.AImean    = NaN;
        S.razao     = NaN;
        S.contemMC  = false;
        S.excessoMC = NaN;
        return
    end
    vsi       = we(k) ./ v0(k) * 100;
    ai        = wm(k) ./ we(k) * 100;
    semMC     = all(isnan(mc(:)));
    S.VSImax  = max(vsi);
    S.VSImean = mean(vsi);
    S.AImin   = min(ai);
    S.AImean  = mean(ai);
    S.razao   = mean(we(k) ./ wh(k));


    %% c) Contencao do MC
    % sem MC (NaN), os indices que dependem dele ficam NaN
    if semMC
        S.AImin     = NaN;
        S.AImean    = NaN;
        S.excessoMC = NaN;
        S.contemMC  = NaN;
        return
    end
    ex          = max([max(max(env(:, 1) - mc(:, 1), 0)), max(max(mc(:, 2) - env(:, 2), 0))]);
    S.excessoMC = ex;
    S.contemMC  = ex < 1e-9;
end
