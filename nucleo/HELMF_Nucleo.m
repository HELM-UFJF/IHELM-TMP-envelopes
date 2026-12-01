function [V1, df1, info] = HELMF_Nucleo(D, F, bat, xi, nmax, nestag)
%HELMF_NUCLEO  HELM canonico (germe branco, matriz constante e Wynn) com
%   regulacao primaria de frequencia e baterias formadoras de rede.
%
%   [V1, df1, info] = HELMF_Nucleo(D, F, bat, xi, nmax, nestag)
%
%   Frequencia (F.ativo = true):
%     - desvio df(gamma) [Hz] como serie de Maclaurin real, df[0] = 0;
%     - geradores com estatismo: P(gamma) = gamma*Pesp - K*df(gamma);
%     - a barra V-theta tambem segue o estatismo, e sua equacao de potencia
%       ativa e a linha adicional que determina df[n].
%   Bateria formadora de rede (modo 'GFM'):
%     - P_b(gamma) = gamma*P0 - K*df(gamma) (fora da banda morta);
%     - estatismo Q-V: |V_k| = Vref - kq*Q_b, embutido como
%       |V_k|^2 = 1 + gamma*(Vref^2 - 1) - 2*Vref*kq*Q_b + kq^2*Q_b^2;
%       Re V_k[n] depende linearmente de Q[n], com coeficiente constante.
%   Bateria limitada em corrente (modo 'CL'):
%     - I_b(gamma) = gamma*Imax*exp(j*phi(gamma));
%     - prioridade de P: Re{V_k*conj(I_b)} = gamma*(P0 - K*df(gamma));
%       na ordem n, df[n-1] ja e conhecido e phi[n-1] sai de uma equacao
%       escalar;
%     - prioridade de Q (reducao de P quando |V_k|*Imax < |P|):
%       Im{V_k*conj(I_b)} = gamma*Qb, com Qb fixo (Qb = 0: corrente so
%       ativa).
%   A matriz de recursao usa so G e B e e fatorada uma unica vez.
%
%   Entradas
%     D   : estrutura de dados (Prepara_dados)
%     F   : .ativo (regulacao primaria), .K (nb x 1, ganho dos geradores
%           e amortecimento da carga, em p.u./Hz; vale tambem para
%           geradores em limite de Q e para a carga das barras de bateria,
%           somado ao ganho da bateria)
%     bat : baterias (vetor de estruturas) com .barra (PQ), .modo ('GFM'
%           ou 'CL'), .P0e e .Ke (potencia e ganho efetivos, ja com a banda
%           morta), .Vref, .kq (p.u. de tensao por p.u. de reativo),
%           .Imax, .prior ('P' ou 'Q'), .Qb e .sinal (sinal da grandeza
%           livre no germe do modo CL: Q na prioridade P, P na prioridade Q)
%     xi, nmax, nestag : tolerancia, ordem maxima e estagnacao do Wynn
%
%   Saidas
%     V1   : tensoes complexas (p.u.)
%     df1  : desvio de frequencia [Hz]
%     info : .conv, .n, .eps, .hist, .estag (convergencia aceita por
%            estagnacao do Wynn com epsilon < 100*xi)

    %% a) Argumentos Opcionais
    if nargin < 6 || isempty(nestag)
        nestag = 15;
    end


    %% ____________________________________________________________________
    %%
    %%                1. DADOS E MATRIZ DE RECURSAO
    %% ____________________________________________________________________

    %% a) Dados Gerais
    nb   = D.nb;
    ref  = D.ref;
    pv   = D.pv;
    Vesp = D.Vesp;
    Sesp = D.Sesp;
    Kf   = F.K(:);

    if ~F.ativo
        Kf = zeros(nb, 1);
    end


    %% b) Ybus: Parte Serie (linhas de soma nula) e Parte Shunt
    Y   = YbusT(D, [], [], []);
    Ysh = full(sum(Y, 2));
    Ysr = Y - spdiags(Ysh, 0, nb, nb);


    %% c) Baterias por Modo
    nbt  = numel(bat);
    modo = cell(nbt, 1);

    for i = 1:nbt
        modo{i} = upper(bat(i).modo);

        if D.tipo(bat(i).barra) ~= 1
            error('HELMF_Nucleo: a barra da bateria deve ser PQ nos dados.');
        end
    end

    iG = find(strcmp(modo, 'GFM'));
    iC = find(strcmp(modo, 'CL'));

    % i. Formadoras de rede: barras com Q incognito e Re V pelo estatismo
    kg   = arrayfun(@(b) b.barra, bat(iG)).';
    kg   = kg(:);
    Vrg  = arrayfun(@(b) b.Vref + (isfield(b, 'elim') && b.elim)*(b.Vrefe - b.Vref), bat(iG)).';
    Vrg  = Vrg(:);
    kqg  = arrayfun(@(b) b.kq, bat(iG)).';
    kqg  = kqg(:);
    Qdg  = -imag(Sesp(kg));
    Pesp = real(Sesp);

    for i = 1:numel(iG)
        Pesp(kg(i)) = Pesp(kg(i)) + bat(iG(i)).P0e;
        Kf(kg(i))   = Kf(kg(i)) + bat(iG(i)).Ke;
    end

    % ii. Limitadas em corrente: germe do angulo da corrente
    kc   = arrayfun(@(b) b.barra, bat(iC)).';
    kc   = kc(:);
    Imax = arrayfun(@(b) b.Imax, bat(iC)).';
    Imax = Imax(:);
    P0c  = arrayfun(@(b) b.P0e, bat(iC)).';
    P0c  = P0c(:);
    Kc   = arrayfun(@(b) b.Ke, bat(iC)).';
    Kc   = Kc(:);
    sgc  = arrayfun(@(b) b.sinal, bat(iC)).';
    sgc  = sgc(:);
    prQ  = arrayfun(@(b) upper(b.prior) == 'Q', bat(iC)).';
    prQ  = logical(prQ(:));
    Qbc  = arrayfun(@(b) b.Qb, bat(iC)).';
    Qbc  = Qbc(:);
    Kc(prQ) = 0;

    % Potencia no germe (V = 1) com modulo Imax
    S0   = P0c + 1j*sgc.*sqrt(max(Imax.^2 - P0c.^2, 0));
    S0(prQ) = sgc(prQ).*sqrt(max(Imax(prQ).^2 - Qbc(prQ).^2, 0)) + 1j*Qbc(prQ);
    U0   = conj(S0)./Imax;
    cphi = real(-1j*conj(U0));
    cphi(prQ) = imag(-1j*conj(U0(prQ)));
    alvo = abs(P0c);
    alvo(prQ) = abs(Qbc(prQ));

    if any(alvo >= Imax) || any(abs(cphi) < 1e-8)
        error('HELMF_Nucleo: grandeza prioritaria da bateria CL igual ou maior que Imax.');
    end

    % iii. Tipos usados na matriz: formadoras de rede como barras PV
    tm      = D.tipo;
    tm(kg)  = 2;
    pvm     = find(tm == 2);
    pqm     = find(tm == 1);


    %% c') Transformadores Reguladores (tap e fase como estados)
    % D.ctrl lista os transformadores com controle ativo (mesma formulacao do
    % HELMT_Nucleo): modo 'V' (modulo do tap regula |V| de uma barra PQ), 'P'
    % (fase regula o fluxo ativo do ramo) ou 'VP'. Os estados de modulo vem
    % primeiro e depois os de fase, logo apos df na matriz de recursao.
    if isfield(D, 'ctrl') && ~isempty(D.ctrl)
        ctrl = D.ctrl;
    else
        ctrl = struct('ramo', {}, 'modo', {}, 'barra', {}, 'Vesp', {}, 'Psp', {});
    end

    nc    = numel(ctrl);
    tcb   = zeros(nc, 1);
    tVc   = zeros(nc, 1);
    tpsp  = zeros(nc, 1);
    hasV  = false(nc, 1);
    hasP  = false(nc, 1);
    cT    = zeros(nc, 1);
    cP    = zeros(nc, 1);
    uP    = zeros(nc, 1);

    for j = 1:nc
        hasV(j) = any(ctrl(j).modo == 'V');
        hasP(j) = any(ctrl(j).modo == 'P');

        if hasP(j) && numel(ctrl(j).ramo) > 1
            error('HELMF_Nucleo: o controle de fluxo admite um unico ramo.');
        end
    end

    cT(hasV) = 1:nnz(hasV);
    cP(hasP) = nnz(hasV) + (1:nnz(hasP));
    ns       = nnz(hasV) + nnz(hasP);
    iV       = find(hasV);
    iP       = find(hasP);

    tlst  = arrayfun(@(c) c.ramo(:), ctrl, 'UniformOutput', false);
    tnr   = cellfun(@numel, tlst);
    tlst  = vertcat(tlst{:}, zeros(0, 1));
    nu    = numel(tlst);
    dono  = zeros(sum(tnr), 1);
    tfim  = cumsum(tnr(:));

    for j = 1:nc
        dono(tfim(j)-tnr(j)+1:tfim(j)) = j;
    end

    tref = 1./D.branch(tlst, 9);
    tyb  = 1./(D.branch(tlst, 3) + 1j*D.branch(tlst, 4));
    tykk = tyb + 1j*D.branch(tlst, 5)/2;
    tkf  = D.branch(tlst, 1);
    tkm  = D.branch(tlst, 2);
    Uo   = exp(1j*D.fase0(tlst));
    tshf = tykk.*tref.^2 - tyb.*tref.*Uo;

    for j = 1:nc
        u = find(dono == j);

        if any(abs(tref(u) - tref(u(1))) > 1e-12)
            error('HELMF_Nucleo: ramos em paralelo devem ter o mesmo tap de base.');
        end

        if hasV(j)
            tcb(j) = ctrl(j).barra;
            tVc(j) = ctrl(j).Vesp;

            if tm(tcb(j)) ~= 1
                error('HELMF_Nucleo: a barra controlada deve ser PQ.');
            end
        end

        if hasP(j)
            tpsp(j) = ctrl(j).Psp;
            uP(j)   = u;
        end
    end

    if F.ativo && any([tkf; tkm] == ref)
        error('HELMF_Nucleo: transformador controlado nao pode ter terminal na barra V-theta.');
    end


    %% d) Triplas da Matriz de Recursao
    % Incognitas: PQ e V-theta -> (Re V, Im V); PV e GFM -> (Q, Im V);
    % ultima incognita: df[n]. Linhas: equacoes de corrente por barra e a
    % equacao de potencia ativa da barra V-theta.
    lf  = 2*nb + 1;
    nx  = lf + ns;
    [kk, mm, g] = find(Ysr);
    ok  = (kk ~= ref) & (mm ~= ref);
    kk  = kk(ok);
    mm  = mm(ok);
    g   = g(ok);
    ePV = (tm(mm) == 2);

    % i. Colunas de Re V (destinos PQ)
    r1 = [2*kk(~ePV)-1; 2*kk(~ePV)];
    c1 = [2*mm(~ePV)-1; 2*mm(~ePV)-1];
    v1 = [real(g(~ePV)); imag(g(~ePV))];

    % ii. Colunas de Im V (todos os destinos)
    r2 = [2*kk-1; 2*kk];
    c2 = [2*mm; 2*mm];
    v2 = [-imag(g); real(g)];

    % iii. Barra V-theta: duas linhas identidade
    r3 = [2*ref-1; 2*ref];
    c3 = [2*ref-1; 2*ref];
    v3 = [1; 1];

    % iv. Barras PV e GFM: coluna 2k-1 e Q[n], que entra como +jQ[n]
    r4 = 2*pvm(:);
    c4 = 2*pvm(:) - 1;
    v4 = ones(numel(pvm), 1);

    % v. Barras GFM: Re V_k[n] = parte conhecida - Vref*kq*Q[n]
    r5 = zeros(0, 1);
    c5 = zeros(0, 1);
    v5 = zeros(0, 1);

    for i = 1:numel(kg)
        sel = (mm == kg(i));
        cg  = -Vrg(i)*kqg(i);
        r5  = [r5; 2*kk(sel)-1; 2*kk(sel)];
        c5  = [c5; (2*kg(i)-1)*ones(2*nnz(sel), 1)];
        v5  = [v5; cg*real(g(sel)); cg*imag(g(sel))];
    end

    % vi. Coluna de df[n] nas linhas de potencia ativa (barras com estatismo)
    dr = find(Kf ~= 0);
    dr = dr(dr ~= ref);
    r6 = 2*dr - 1;
    c6 = lf*ones(numel(dr), 1);
    v6 = Kf(dr);

    % vii. Linha da barra V-theta: Re{(Ysr*V[n])_ref} + K_ref*df[n]
    [~, mr, gr] = find(Ysr(ref, :));
    mr = mr(:);
    gr = gr(:);
    okr = (mr ~= ref);
    mr  = mr(okr);
    gr  = gr(okr);
    r7 = zeros(0, 1);
    c7 = zeros(0, 1);
    v7 = zeros(0, 1);

    if F.ativo
        for i = 1:numel(mr)
            m = mr(i);

            if tm(m) == 1
                r7 = [r7; lf];
                c7 = [c7; 2*m-1];
                v7 = [v7; real(gr(i))];
            elseif any(kg == m)
                j  = find(kg == m);
                r7 = [r7; lf];
                c7 = [c7; 2*m-1];
                v7 = [v7; -Vrg(j)*kqg(j)*real(gr(i))];
            end

            r7 = [r7; lf];
            c7 = [c7; 2*m];
            v7 = [v7; -imag(gr(i))];
        end

        r7 = [r7; lf];
        c7 = [c7; lf];
        v7 = [v7; Kf(ref)];
    else
        r7 = lf;
        c7 = lf;
        v7 = 1;
    end

    % viii. Estados dos transformadores (colunas e linhas de borda)
    lV = lf + cT(iV);
    lP = lf + cP(iP);
    r8 = zeros(0, 1);
    c8 = zeros(0, 1);
    v8 = zeros(0, 1);

    if nc > 0
        a1k = 2*tref.*tykk - tyb.*Uo;
        a1m = -tyb.*conj(Uo);
        bk  = -1j*tyb.*tref.*Uo;
        bm  = 1j*tyb.*tref.*conj(Uo);
        uV  = find(hasV(dono));
        uF  = find(hasP(dono));
        clV = lf + cT(dono(uV));
        clF = lf + cP(dono(uF));
        r8  = [2*tkf(uV)-1; 2*tkf(uV); 2*tkm(uV)-1; 2*tkm(uV); ...
               2*tkf(uF)-1; 2*tkf(uF); 2*tkm(uF)-1; 2*tkm(uF)];
        c8  = [clV; clV; clV; clV; clF; clF; clF; clF];
        v8  = [real(a1k(uV)); imag(a1k(uV)); real(a1m(uV)); imag(a1m(uV)); ...
               real(bk(uF)); imag(bk(uF)); real(bm(uF)); imag(bm(uF))];

        % Linhas de tensao: Re(Vc[n]) = kappa[n]
        r8 = [r8; lV];
        c8 = [c8; 2*tcb(iV) - 1];
        v8 = [v8; ones(numel(iV), 1)];

        % Linhas de fluxo (ramo unico): Re(Ik[n]) = ...
        for j = iP.'
            u    = uP(j);
            col  = lf + cP(j);
            coef = tyb(u)*tref(u)*Uo(u);
            r8   = [r8; col];
            c8   = [c8; col];
            v8   = [v8; real(-1j*coef)];
            bs   = [tkf(u), tkm(u)];
            sn   = [1, -1];

            for i = 1:2
                b_ = bs(i);

                if b_ == ref
                    continue
                end

                jg = find(kg == b_);

                if tm(b_) ~= 2
                    r8 = [r8; col];
                    c8 = [c8; 2*b_-1];
                    v8 = [v8; sn(i)*real(coef)];
                elseif ~isempty(jg)
                    % Re V_k[n] = K - Vref*kq*Q[n] na barra formadora de rede
                    r8 = [r8; col];
                    c8 = [c8; 2*b_-1];
                    v8 = [v8; -sn(i)*real(coef)*Vrg(jg)*kqg(jg)];
                end

                r8 = [r8; col];
                c8 = [c8; 2*b_];
                v8 = [v8; -sn(i)*imag(coef)];
            end

            % Parcela do tau[n] na linha de fluxo (modo VP)
            if hasV(j)
                r8 = [r8; col];
                c8 = [c8; lf + cT(j)];
                v8 = [v8; real(2*tref(u)*tykk(u) - tyb(u)*Uo(u))];
            end
        end
    end

    M = sparse([r1; r2; r3; r4; r5; r6; r7; r8], [c1; c2; c3; c4; c5; c6; c7; c8], ...
               [v1; v2; v3; v4; v5; v6; v7; v8], nx, nx);


    %% e) Fatoracao LU (uma unica vez)
    [Lm, Um, Pm, Qm] = lu(M);
    dUm = abs(diag(Um));
    info.singular = (min(dUm) < 1e-13*max(dUm));

    if info.singular
        V1        = nan(nb, 1);
        df1       = nan;
        info.conv = false;
        info.n    = 0;
        info.eps  = inf;
        info.hist = zeros(0, 1);
        info.estag = false;
        info.a    = nan(nc, 1);
        info.f    = nan(nc, 1);
        return
    end



    %% ____________________________________________________________________
    %%
    %%                        2. RECURSAO
    %% ____________________________________________________________________

    %% a) Alocacao e Solucao Germinal (n = 0)
    V   = zeros(nb, nmax + 1);
    W   = zeros(nb, nmax + 1);
    Q   = zeros(nb, nmax + 1);
    df  = zeros(1, nmax + 1);
    Is  = zeros(1, nmax + 1);
    phi = zeros(numel(iC), nmax + 1);
    U   = zeros(numel(iC), nmax + 1);
    tau  = zeros(nc, nmax + 1);
    fi   = zeros(nc, nmax + 1);
    Ut   = zeros(nc, nmax + 1);
    Aser = zeros(nu, nmax + 1);
    Bser = zeros(nu, nmax + 1);
    Iks  = zeros(nu, nmax + 1);
    Ut(:, 1) = 1;
    V(:, 1)   = 1;
    W(:, 1)   = 1;
    U(:, 1)   = U0;
    phi(:, 1) = angle(U0);


    %% b) Wynn: Somas Parciais (tensoes e desvio de frequencia)
    sS       = [V(:, 1); df(1); tau(:, 1); fi(:, 1)];
    wS       = [];
    est_ant  = sS;
    % Wynn em blocos (mesmo resultado ordem a ordem): as ordens de um bloco
    % sao calculadas antes e os criterios de parada percorrem o bloco em
    % sequencia; as ordens calculadas alem da parada sao descartadas.
    % Bloco limitado pela memoria da tabela (nl*niveis*(B+1) complexos).
    nlS      = numel(sS);
    Bw       = max(1, min(16, floor(4e6/(nlS*min(nmax, 400))) - 1));
    SS       = zeros(nlS, Bw);
    np       = 0;
    parar    = false;
    [wS, ~]  = Wynn_Bloco([], sS);
    melhor   = sS;
    eps_melh = inf;
    nbest    = 0;
    info.conv = false;
    nfin     = nmax;
    hist     = nan(nmax, 1);


    %% c) Laco das Ordens n = 1, 2, ...
    for n = 1:nmax

        %% c1) Angulo da Corrente das Baterias CL: phi[n-1] (n >= 2)
        % Re{conj(U[n-1]) + sum_{i=1}^{n-1} V_k[i]*conj(U[n-1-i])}*Imax
        %   = -K*df[n-1], com U[n-1] = j*phi[n-1]*U0 + parte conhecida.
        if n >= 2 && ~isempty(iC)
            m   = n - 1;
            Ukn = (1j/m)*sum((1:m-1).*phi(:, 2:m).*U(:, m:-1:2), 2);
            Zk  = conj(Ukn) + sum(V(kc, 2:n).*conj(U(:, n-1:-1:1)), 2);
            Zr  = real(Zk);
            Zr(prQ) = imag(Zk(prQ));
            phi(:, n) = (-Kc*df(n)./Imax - Zr)./cphi;
            U(:, n)   = Ukn + 1j*phi(:, n).*U0;
        end


        %% c2) Valores Conhecidos: V-theta, Re V das PV e parte de Re V das GFM
        K = zeros(nb, 1);
        d1 = (n == 1);

        if n == 1
            K(ref) = Vesp(ref) - 1;
            K(pv)  = (Vesp(pv).^2 - 1)/2;
        else
            K(pv) = -0.5*real(sum(V(pv, 2:n).*conj(V(pv, n:-1:2)), 2));
        end

        for i = 1:numel(kg)
            k   = kg(i);
            qq  = 0;
            vv  = 0;

            % Q_b[i] = Q[i] + Qd*delta(i,1), i = 1..n-1
            if n > 1
                Qb    = Q(k, 2:n);
                Qb(1) = Qb(1) + Qdg(i);
                qq    = sum(Qb.*Qb(end:-1:1));
                vv    = real(sum(V(k, 2:n).*conj(V(k, n:-1:2))));
            end

            K(k) = 0.5*((Vrg(i)^2 - 1)*d1 - 2*Vrg(i)*kqg(i)*Qdg(i)*d1 + kqg(i)^2*qq - vv);
        end


        %% c3) Lado Direito das Equacoes de Corrente
        r  = zeros(nb, 1);
        Wc = conj(W(:, n));
        Ds = zeros(nb, 1);

        % Parte conhecida do estatismo: -K*sum_{i=1}^{n-1} df[i]*conj(W[n-i])
        if n > 1
            Ds = Kf.*sum(df(2:n).*conj(W(:, n:-1:2)), 2);
        end

        r(pqm) = conj(Sesp(pqm)).*Wc(pqm) - Ds(pqm) - Ysh(pqm).*V(pqm, n);

        if ~isempty(pvm)
            Qs = zeros(numel(pvm), 1);

            if n > 1
                Qs = sum(Q(pvm, 2:n).*conj(W(pvm, n:-1:2)), 2);
            end

            r(pvm) = Pesp(pvm).*Wc(pvm) - Ds(pvm) - 1j*Qs - Ysh(pvm).*V(pvm, n);
        end

        % Corrente das baterias CL: coeficiente de gamma^n de gamma*Imax*U
        r(kc) = r(kc) + Imax.*U(:, n);
        r = r - Ysr*K;


        %% c3') Correntes de Desvio dos Transformadores Controlados
        % A[n] e B[n] com tau[n] = phi[n] = 0; as parcelas de tau[n] e phi[n]
        % estao na matriz.
        Rn = zeros(nu, 1);

        if nu > 0
            Un = zeros(nc, 1);

            if n > 1 && ~isempty(iP)
                Un(iP) = (1j/n)*sum((1:n-1).*fi(iP, 2:n).*Ut(iP, n:-1:2), 2);
            end

            Aser(:, n+1) = sum(tau(dono, 2:n).*tau(dono, n:-1:2), 2);
            Bser(:, n+1) = sum(tau(dono, 2:n).*Ut(dono, n:-1:2), 2) + tref.*Un(dono);
            devk = tykk.*sum(Aser(:, 2:n+1).*V(tkf, n:-1:1), 2) ...
                - tyb.*Uo.*sum(Bser(:, 2:n+1).*V(tkm, n:-1:1), 2);
            devm = -tyb.*conj(Uo).*sum(conj(Bser(:, 2:n+1)).*V(tkf, n:-1:1), 2);
            r    = r - accumarray([tkf; tkm], [devk; devm], [nb, 1]);
            Rn   = tshf.*V(tkf, n) + devk;
        end


        %% c4) Vetor do Lado Direito do Sistema Real
        rhs = zeros(nx, 1);
        rhs(1:2:2*nb) = real(r);
        rhs(2:2:2*nb) = imag(r);
        rhs(2*ref-1)  = real(K(ref));
        rhs(2*ref)    = 0;

        % Equacoes de tensao dos taps: Re(Vc[n]) = kappa[n]
        if ~isempty(iV)
            if n == 1
                rhs(lV) = (tVc(iV).^2 - 1)/2;
            else
                rhs(lV) = -0.5*real(sum(V(tcb(iV), 2:n).*conj(V(tcb(iV), n:-1:2)), 2));
            end
        end

        % Equacoes de fluxo das fases: Re(Ik[n]) = Psp*delta - sum Re(Vk*conj(Ik))
        for j = iP.'
            u    = uP(j);
            acc  = real(sum(V(tkf(u), n:-1:2).*conj(Iks(u, 2:n))));
            alvo_ = tpsp(j)*(n == 1);
            lado = alvo_ - acc - real(Rn(u));
            bs   = [tkf(u), tkm(u)];
            sn   = [1, -1];

            for i = 1:2
                if tm(bs(i)) == 2 || bs(i) == ref
                    lado = lado - sn(i)*real(tyb(u)*tref(u)*Uo(u)*K(bs(i)));
                end
            end

            rhs(lf + cP(j)) = lado;
        end

        % Equacao de potencia ativa da barra V-theta
        if F.ativo
            Vs1 = Vesp(ref) - 1;
            lad = Pesp(ref)*d1 - real(Ysr(ref, :)*K) - real(Ysh(ref)*V(ref, n));

            if n >= 2
                lad = lad - real(Vs1*conj(Is(n)));
            end

            rhs(lf) = lad;
        end


        %% c5) Solucao (matriz constante ja fatorada)
        x = Qm*(Um\(Lm\(Pm*rhs)));


        %% c6) Coeficientes de Ordem n
        Vn      = x(1:2:2*nb) + 1j*x(2:2:2*nb);
        Vn(pvm) = K(pvm) + 1j*x(2*pvm);
        Vn(ref) = K(ref);

        for i = 1:numel(kg)
            Vn(kg(i)) = K(kg(i)) - Vrg(i)*kqg(i)*x(2*kg(i)-1) + 1j*x(2*kg(i));
        end

        V(:, n+1)   = Vn;
        Q(pvm, n+1) = x(2*pvm-1);
        df(n+1)     = x(lf);

        % Estados dos transformadores
        if nc > 0
            tau(iV, n+1) = x(lV);
            fi(iP, n+1)  = x(lP);
            Ut(:, n+1)   = Un + 1j*fi(:, n+1);
            Aser(:, n+1) = Aser(:, n+1) + 2*tref.*tau(dono, n+1);
            Bser(:, n+1) = Bser(:, n+1) + tau(dono, n+1) + 1j*tref.*fi(dono, n+1);
            Iks(:, n+1)  = Rn + tyb.*tref.*Uo.*(V(tkf, n+1) - V(tkm, n+1)) ...
                + (2*tref.*tykk - tyb.*Uo).*tau(dono, n+1) - 1j*tyb.*tref.*Uo.*fi(dono, n+1);
        end

        % Corrente da barra V-theta (para a ordem seguinte)
        Is(n+1) = Ysr(ref, :)*Vn + Ysh(ref)*V(ref, n);

        % Recursao do inverso da tensao
        W(:, n+1) = -sum(W(:, 1:n).*V(:, n+1:-1:2), 2);
        % TMP (barras PQ): W[n] = 1/sum_{m=0}^{n} V[m] - sum_{m=0}^{n-1} W[m]
        if isfield(D, 'tmp') && D.tmp && ~isempty(pqm)
            SVt         = sS(1:nb) + V(:, n+1);
            W(pqm, n+1) = 1./SVt(pqm) - sum(W(pqm, 1:n), 2);
        end


        %% c7) Wynn e Criterio de Parada
        sS       = sS + [V(:, n+1); df(n+1); tau(:, n+1); fi(:, n+1)];
        np       = np + 1;
        SS(:, np) = sS;

        if np < Bw && n < nmax
            continue
        end

        [wS, EB] = Wynn_Bloco(wS, SS(:, 1:np));
        n0       = n - np;

        for q = 1:np
            nq       = n0 + q;
            eS       = EB(:, q);
            epsn     = max(abs(eS - est_ant));
            est_ant  = eS;
            hist(nq) = epsn;

            if all(isfinite(eS)) && epsn < eps_melh
                eps_melh = epsn;
                melhor   = eS;
                nbest    = nq;
            end

            if epsn < xi
                info.conv = true;
                nfin      = nq;
                parar     = true;
                break
            elseif nq - nbest >= nestag
                nfin  = nq;
                parar = true;
                break
            end
        end

        np = 0;

        if parar
            break
        end
    end



    %% ____________________________________________________________________
    %%
    %%                          3. SAIDA
    %% ____________________________________________________________________
    V1  = melhor(1:nb);
    df1 = real(melhor(nb+1));

    % Tap (modulo) e fase [rad] dos transformadores de D.ctrl
    tu1    = tfim - tnr(:) + 1;
    info.a = 1./(tref(tu1) + real(melhor(nb+1+(1:nc))));
    info.f = angle(Uo(tu1)) + real(melhor(nb+1+nc+(1:nc)));
    info.singular = false;

    % Parada por estagnacao com erro abaixo de 100*xi: piso numerico do
    % Wynn em sistemas grandes, aceito como convergencia
    info.estag = false;

    if ~info.conv && eps_melh < 100*xi
        info.conv  = true;
        info.estag = true;
    end

    % Tensao especificada imposta nas barras PV e V-theta
    V1(ref) = Vesp(ref);
    V1(pv)  = Vesp(pv).*V1(pv)./abs(V1(pv));

    info.n    = nfin;
    info.eps  = eps_melh;
    info.hist = hist(1:nfin);

end
