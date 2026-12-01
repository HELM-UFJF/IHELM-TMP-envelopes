function [w, est] = Wynn_Bloco(w, S)
%WYNN_BLOCO  Algoritmo epsilon de Wynn para um bloco de somas parciais.
%
%   Processa de uma vez as B somas parciais consecutivas S(:,1:B) (uma
%   ordem por coluna) com o MESMO resultado de B chamadas a Wynn_Passo
%   (mesmas operacoes aritmeticas sobre cada elemento da tabela epsilon).
%
%   Na tabela epsilon, a celula (m, L) (antidiagonal m do bloco, nivel L)
%   depende apenas de (m, L-1), (m-1, L-1) e (m-1, L-2). Portanto todas as
%   celulas com m + L constante sao independentes e processadas em uma
%   unica operacao vetorial (frente de onda), o que reduz de B*n para
%   n + B o numero de passos sequenciais (e do custo de interpretacao).
%
%   w   : estado ([] na primeira chamada), o mesmo de Wynn_Passo
%   S   : somas parciais, uma ordem por coluna (nl x B)
%   est : estimativas do limite por ordem do bloco (nl x B)


    %% a) Estado Inicial e Dimensoes
    nl = size(S, 1);
    B  = size(S, 2);

    if isempty(w)
        w.ant = S(:, 1);
        w.mod = abs(S(:, 1));
        w.dep = zeros(nl, 1);
        est   = zeros(nl, B);
        est(:, 1) = S(:, 1);

        if B == 1
            return
        end

        [w, e2] = Wynn_Bloco(w, S(:, 2:B));
        est(:, 2:B) = e2;
        return
    end

    % Uma ordem so: a versao incremental e mais barata
    if B == 1
        [w, est] = Wynn_Passo(w, S);
        return
    end

    n0   = size(w.ant, 2);
    Lmax = n0 + B;
    nlev = Lmax + 1;


    %% b) Tabela do Bloco (colunas: nivel + nlev*m, m = 0 e a antidiagonal anterior)
    % Coluna extra de zeros no final (elemento nulo do nivel -1)
    nc = nlev*(B + 1) + 1;
    X  = zeros(nl, nc);
    M  = zeros(nl, nc);
    V  = false(nl, nc);
    zc = nc;

    X(:, 1:n0) = w.ant;
    M(:, 1:n0) = w.mod;
    V(:, 1:n0) = bsxfun(@le, 0:n0-1, w.dep);

    % Nivel 0 de cada ordem do bloco
    c0 = 1 + nlev*(1:B);
    X(:, c0) = S;
    M(:, c0) = abs(S);
    V(:, c0) = true;


    %% c) Frentes de Onda t = m + L
    for t = 1:(n0 + 2*B - 1)
        mlo = max(1, ceil((t - n0 + 1)/2));
        mhi = min(B, t);

        if mlo > mhi
            continue
        end

        m  = mlo:mhi;
        L  = t - m;
        cA = 1 + L + nlev*m;
        cP = cA - nlev;
        cQ = cP - 1;
        cQ(L == 0) = zc;

        % i. Diferenca e teste de quebra (serie estacionaria)
        xa = X(:, cA);
        d  = xa - X(:, cP);
        ok = V(:, cA) & V(:, cP) ...
            & (abs(d) > 1e-13*max(max(M(:, cA), M(:, cP)), 1e-300));

        % ii. Regra do losango
        e  = X(:, cQ) + 1./d;
        me = abs(e);
        ok = ok & (me < Inf);

        cN = cA + 1;
        X(:, cN) = e;
        M(:, cN) = me;
        V(:, cN) = ok;
    end


    %% d) Estimativas (nivel par mais alto valido) por ordem
    est = zeros(nl, B);
    r   = (1:nl).';

    for q = 1:B
        cq  = (1 + nlev*q) + (0:n0+q);
        dep = sum(V(:, cq(2:end)), 2);
        par = dep - mod(dep, 2);
        est(:, q) = X(r + nl*(cq(1) - 1 + par));

        if q == B
            wd = dep;
        end
    end


    %% e) Novo Estado
    cB    = (1 + nlev*B) + (0:n0+B-1);
    w.ant = X(:, cB);
    w.mod = M(:, cB);
    w.dep = wd;
end
