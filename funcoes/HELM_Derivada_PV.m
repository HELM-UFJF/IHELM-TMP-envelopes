%% HELM_Derivada_PV.m
% Sensibilidade holomorfica dV/dlambda_k do HELM canonico com barras PV.
% lambda_k multiplica a injecao liquida da barra k: S_k nas PQ e apenas
% P_k nas PV (|V| imposto, Q livre). Barra de referencia nao varia.
% Modo direto sobre a recursao: V[n], W[n], Q[n] e suas derivadas.
%
%   [dV, V0, dVn] = HELM_Derivada_PV(D, S0, nterm, usaWynn, barras, dirs)
%   dV : (nb x nb) dV(:,k) = dV/dlambda_k (soma da serie ate nterm)
%   V0 : solucao nominal (soma da serie ate nterm)
%
% Uso generalizado (opcional): barras (np x 1) e dirs (np x 1, complexo)
% definem np parametros; o parametro j soma (p_j - 1) * dirs(j) a injecao
% da barra barras(j) (permite carga e geracao distribuida na mesma barra).
% Neste caso dV(:, j) = dV/dp_j. Sem esses argumentos, barras = 1:nb e
% dirs = S0 (escala da injecao liquida de cada barra).
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function [dV, V0, dVn] = HELM_Derivada_PV(D, S0, nterm, usaWynn, barras, dirs)
    if nargin < 4
        usaWynn = false;
    end
    if nargin < 6
        barras = (1:D.nb)';
        dirs   = S0(barras);
    end


    %% a) Dados e Matriz Constante
    nb      = D.nb;
    ref     = D.ref;
    pv      = D.pv(:);
    Y       = YbusT(D, [], [], []);
    Ysh     = full(sum(Y, 2));
    Ysr     = full(Y - spdiags(Ysh, 0, nb, nb));
    ePV     = false(nb, 1);
    ePV(pv) = true;
    M = zeros(2*nb, 2*nb);
    for k = 1:nb
        if k == ref
            M(2*k-1, 2*k-1) = 1;
            M(2*k, 2*k)     = 1;
            continue
        end
        for m = 1:nb
            if m == ref
                continue
            end
            g = Ysr(k, m);
            if ~ePV(m)
                M(2*k-1, 2*m-1) = M(2*k-1, 2*m-1) + real(g);
                M(2*k, 2*m-1)   = M(2*k, 2*m-1) + imag(g);
            end
            M(2*k-1, 2*m) = M(2*k-1, 2*m) - imag(g);
            M(2*k, 2*m)   = M(2*k, 2*m) + real(g);
        end
        if ePV(k)
            M(2*k, 2*k-1) = M(2*k, 2*k-1) + 1;
        end
    end
    Minv = inv(M);
    usaTMP = isfield(D, 'tmp') && D.tmp;
    pq     = find(D.tipo == 1);
    P0   = real(S0);


    %% b) Serie Nominal
    V       = zeros(nb, nterm + 1);
    W       = zeros(nb, nterm + 1);
    Q       = zeros(nb, nterm + 1);
    V(:, 1) = 1;
    W(:, 1) = 1;
    for n = 1:nterm
        K = zeros(nb, 1);
        if n == 1
            K(ref) = D.Vesp(ref) - 1;
            K(pv)  = (D.Vesp(pv).^2 - 1) / 2;
        elseif ~isempty(pv)
            K(pv) = -0.5 * real(sum(V(pv, 2:n) .* conj(V(pv, n:-1:2)), 2));
        end
        Wc = conj(W(:, n));
        r  = conj(S0) .* Wc - Ysh .* V(:, n);
        if ~isempty(pv)
            Qs = zeros(numel(pv), 1);
            if n > 1
                Qs = sum(Q(pv, 2:n) .* conj(W(pv, n:-1:2)), 2);
            end
            r(pv) = P0(pv) .* Wc(pv) - 1j * Qs - Ysh(pv) .* V(pv, n);
        end
        r            = r - Ysr * K;
        rhs          = zeros(2*nb, 1);
        rhs(1:2:end) = real(r);
        rhs(2:2:end) = imag(r);
        rhs(2*ref-1) = K(ref);
        rhs(2*ref)   = 0;
        x            = Minv * rhs;
        Vn           = x(1:2:end) + 1j * x(2:2:end);
        Vn(pv)       = K(pv) + 1j * x(2*pv);
        Vn(ref)      = K(ref);
        V(:, n+1)    = Vn;
        Q(pv, n+1)   = x(2*pv-1);
        W(:, n+1)    = -sum(W(:, 1:n) .* V(:, n+1:-1:2), 2);
        if usaTMP
            SVt          = sum(V(:, 1:n+1), 2);
            W(pq, n+1)   = 1 ./ SVt(pq) - sum(W(pq, 1:n), 2);
        end
    end
    if usaWynn
        [~, est] = Wynn_Bloco([], cumsum(V, 2));
        V0       = est(:, end);
    else
        V0 = sum(V, 2);
    end


    %% c) Serie das Derivadas (uma direcao por barra nao-referencia)
    dV  = zeros(nb, numel(barras));
    dVn = zeros(1, nterm + 1);
    for jj = 1:numel(barras)
        k  = barras(jj);
        sk = dirs(jj);
        if k == ref
            continue
        end
        dVs  = zeros(nb, nterm + 1);
        dWs  = zeros(nb, nterm + 1);
        dQs  = zeros(nb, nterm + 1);
        e    = zeros(nb, 1);
        e(k) = 1;
        for n = 1:nterm
            dK = zeros(nb, 1);
            if n > 1 && ~isempty(pv)
                dK(pv) = -0.5 * real(sum(dVs(pv, 2:n) .* conj(V(pv, n:-1:2)) + V(pv, 2:n) .* conj(dVs(pv, n:-1:2)), 2));
            end
            % PQ: dS_k = S0_k (P e Q); derivada da recursao de corrente
            dr = conj(sk) * e .* conj(W(:, n)) + conj(S0) .* conj(dWs(:, n)) - Ysh .* dVs(:, n);
            if ~isempty(pv)
                dQsum = zeros(numel(pv), 1);
                if n > 1
                    dQsum = sum(dQs(pv, 2:n) .* conj(W(pv, n:-1:2)) + Q(pv, 2:n) .* conj(dWs(pv, n:-1:2)), 2);
                end
                dPk = zeros(numel(pv), 1);
                dPk(pv == k) = real(sk);
                dr(pv) = dPk .* conj(W(pv, n)) + P0(pv) .* conj(dWs(pv, n)) - 1j * dQsum - Ysh(pv) .* dVs(pv, n);
            end
            dr           = dr - Ysr * dK;
            rhs          = zeros(2*nb, 1);
            rhs(1:2:end) = real(dr);
            rhs(2:2:end) = imag(dr);
            rhs(2*ref-1) = 0;
            rhs(2*ref)   = 0;
            x            = Minv * rhs;
            dVk          = x(1:2:end) + 1j * x(2:2:end);
            dVk(pv)      = dK(pv) + 1j * x(2*pv);
            dVk(ref)     = 0;
            dVs(:, n+1)  = dVk;
            dQs(pv, n+1) = x(2*pv-1);
            acc = zeros(nb, 1);
            for i = 0:n-1
                acc = acc + dWs(:, i+1) .* V(:, n-i+1) + W(:, i+1) .* dVs(:, n-i+1);
            end
            dWs(:, n+1) = -acc;
            if usaTMP
                SVt             = sum(V(:, 1:n+1), 2);
                dSV             = sum(dVs(:, 1:n+1), 2);
                dWs(pq, n+1)    = -dSV(pq) ./ SVt(pq).^2 - sum(dWs(pq, 1:n), 2);
            end
        end
        if usaWynn
            [~, est] = Wynn_Bloco([], cumsum(dVs, 2));
            dV(:, jj) = est(:, end);
        else
            dV(:, jj) = sum(dVs, 2);
        end
        dVn(end) = max(dVn(end), max(abs(dVs(:, end))));
    end
end
