%% Resolve_Limites_Q.m
% HELM canonico com limites de potencia reativa dos geradores (PV -> PQ).
% Laco externo de comutacao: resolve, calcula Qg das barras PV, fixa em
% Qmax/Qmin as que violam (a barra passa a PQ com Q = limite) e devolve ao
% controle de tensao as barras em limite cuja tensao ja ultrapassou o valor
% especificado. Nenhum Newton-Raphson.
%
%   [V, D2, ativo] = Resolve_Limites_Q(D, Sesp, ativo0)
%
% Entradas
%   D      : dados do caso (Prepara_dados), com Qmin, Qmax e Qd
%   Sesp   : injecao liquida especificada (cargas ja escaladas)
%   ativo0 : (opcional) conjunto inicial de barras em limite
%            (+1 em Qmax, -1 em Qmin, 0 sem limite)
%
% Saidas
%   V      : tensoes complexas
%   D2     : dados com o conjunto final de barras PV
%   ativo  : conjunto final de barras em limite (nb x 1)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function [V, D2, ativo] = Resolve_Limites_Q(D, Sesp, ativo0)

    %% a) Dados iniciais
    nb      = D.nb;
    Y       = full(YbusT(D, [], [], []));
    D0      = D;
    D0.Sesp = Sesp;
    ativo   = zeros(nb, 1);
    if nargin > 2 && ~isempty(ativo0)
        ativo = ativo0;
    end
    tol  = 1e-9;
    hist = {};


    %% b) Laco de comutacao
    for it = 1:40
        % monta os dados com o conjunto atual de barras limitadas
        D2 = D0;
        for b = find(ativo(:)' ~= 0)
            D2.tipo(b) = 1;
            if ativo(b) > 0
                ql = D.Qmax(b);
            else
                ql = D.Qmin(b);
            end
            D2.Sesp(b) = real(Sesp(b)) + 1j * (ql - D.Qd(b));
        end
        D2.pv = find(D2.tipo == 2);
        D2.pq = find(D2.tipo == 1);
        % resolve e calcula o reativo gerado
        V  = Resolve_HELM(D2, D2.Sesp);
        S  = V .* conj(Y * V);
        Qg = imag(S) + D.Qd;
        % violacoes de limite nas barras PV
        mudou = false;
        novo  = ativo;
        for b = D2.pv(:)'
            if Qg(b) > D.Qmax(b) + tol
                novo(b) = 1;
                mudou   = true;
            elseif Qg(b) < D.Qmin(b) - tol
                novo(b) = -1;
                mudou   = true;
            end
        end
        % retorno ao controle de tensao
        if ~mudou
            for b = find(ativo(:)' ~= 0)
                if ativo(b) > 0 && abs(V(b)) > D.Vesp(b) + 1e-9
                    novo(b) = 0;
                    mudou   = true;
                elseif ativo(b) < 0 && abs(V(b)) < D.Vesp(b) - 1e-9
                    novo(b) = 0;
                    mudou   = true;
                end
            end
        end
        if ~mudou
            return
        end
        % protecao contra ciclos
        chave = sprintf('%d,', novo);
        if any(strcmp(hist, chave))
            ativo = novo;
            return
        end
        hist{end + 1} = chave;
        ativo = novo;
    end
end
