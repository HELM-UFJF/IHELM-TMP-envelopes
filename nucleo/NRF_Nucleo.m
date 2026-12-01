function [V, df, info] = NRF_Nucleo(D, F, bat, tol, itmax, Vini)
%NRF_NUCLEO  Newton-Raphson retangular com Jacobiano analitico esparso, regulacao
%   primaria de frequencia e baterias formadoras de rede ou limitadas em
%   corrente (mesmo modelo do HELMF_Nucleo, para validacao).
%
%   [V, df, info] = NRF_Nucleo(D, F, bat, tol, itmax, Vini)
%
%   Incognitas: Re V e Im V (exceto V-theta) e df [Hz] (F.ativo).
%   Equacoes por barra (linha 1 / linha 2):
%     - PQ      : P / Q especificados;
%     - PV      : P = Pesp - K*df / |V|^2 = Vesp^2;
%     - GFM     : P_b = P0 - K*df / |V|^2 = (Vref - kq*Q_b)^2;
%     - CL      : P_b = P0 - K*df (ou Q_b = Qb, prioridade Q) / |I_b|^2 = Imax^2;
%     - V-theta : P = Pesp - K*df (linha adicional, so com F.ativo).
%   Partida plana, ou Vini (opcional): a equacao |I_b|^2 = Imax^2 admite
%   dois ramos (Q_b > 0 ou Q_b < 0), e a partida na solucao anterior do
%   laco de eventos mantem o NR no ramo da saturacao.

    %% ____________________________________________________________________
    %%
    %%                     1. DADOS E INICIALIZACAO
    %% ____________________________________________________________________

    %% a) Dados Gerais
    nb   = D.nb;
    ref  = D.ref;
    pv   = D.pv;
    Vesp = D.Vesp;
    Sesp = D.Sesp;
    Y    = YbusT(D, [], [], []);
    Kf   = F.K(:);
    nbt  = numel(bat);


    %% b) Baterias
    kb   = zeros(nbt, 1);
    gfm  = false(nbt, 1);
    P0   = zeros(nbt, 1);
    Kb   = zeros(nbt, 1);
    Vr   = zeros(nbt, 1);
    kq   = zeros(nbt, 1);
    Imax = zeros(nbt, 1);
    prQ  = false(nbt, 1);
    prV  = false(nbt, 1);
    elm  = false(nbt, 1);
    prE  = false(nbt, 1);
    Zs   = zeros(nbt, 1);
    Emx  = zeros(nbt, 1);
    Qbt  = zeros(nbt, 1);

    for i = 1:nbt
        prQ(i)  = strcmpi(bat(i).modo, 'CL') && upper(bat(i).prior) == 'Q';
        prV(i)  = strcmpi(bat(i).modo, 'CL') && upper(bat(i).prior) == 'V';
        elm(i)  = strcmpi(bat(i).modo, 'GFM') && isfield(bat, 'elim') && bat(i).elim;
        prE(i)  = strcmpi(bat(i).modo, 'CL') && upper(bat(i).prior) == 'E';
        Zs(i)   = bat(i).Zs;
        Emx(i)  = bat(i).Emax;
        Qbt(i)  = bat(i).Qb;
        kb(i)   = bat(i).barra;
        gfm(i)  = strcmpi(bat(i).modo, 'GFM');
        P0(i)   = bat(i).P0e;
        Kb(i)   = bat(i).Ke;
        Vr(i)   = bat(i).Vref;
        kq(i)   = bat(i).kq;
        Imax(i) = bat(i).Imax;
    end


    %% b') Transformadores Reguladores (tap e fase como incognitas)
    % D.ctrl: modo 'V' (modulo do tap regula |V| de uma barra), 'P' (fase
    % regula o fluxo ativo do ramo) ou 'VP', como no HELMF_Nucleo.
    if isfield(D, 'ctrl') && ~isempty(D.ctrl)
        ctrl = D.ctrl;
    else
        ctrl = struct('ramo', {}, 'modo', {}, 'barra', {}, 'Vesp', {}, 'Psp', {});
    end

    nc   = numel(ctrl);
    tcb  = zeros(nc, 1);
    tVc  = zeros(nc, 1);
    tpsp = zeros(nc, 1);
    hasV = false(nc, 1);
    hasP = false(nc, 1);

    for j = 1:nc
        hasV(j) = any(ctrl(j).modo == 'V');
        hasP(j) = any(ctrl(j).modo == 'P');

        if hasV(j)
            tcb(j) = ctrl(j).barra;
            tVc(j) = ctrl(j).Vesp;
        end

        if hasP(j)
            tpsp(j) = ctrl(j).Psp;

            if numel(ctrl(j).ramo) > 1
                error('NRF_Nucleo: o controle de fluxo admite um unico ramo.');
            end
        end
    end

    tlst = arrayfun(@(c) c.ramo(:), ctrl, 'UniformOutput', false);
    tnr  = cellfun(@numel, tlst);
    tlst = vertcat(tlst{:}, zeros(0, 1));
    dono = zeros(sum(tnr), 1);
    tfim = cumsum(tnr(:));

    for j = 1:nc
        dono(tfim(j)-tnr(j)+1:tfim(j)) = j;
    end

    tu1  = tfim - tnr(:) + 1;
    ta   = D.branch(tlst(tu1), 9);
    tfs  = D.fase0(tlst(tu1));
    iV   = find(hasV);
    iP   = find(hasP);
    nV   = numel(iV);
    nP   = numel(iP);
    nct  = nV + nP;
    tkf  = D.branch(tlst, 1);
    tkm  = D.branch(tlst, 2);
    tyb  = 1./(D.branch(tlst, 3) + 1j*D.branch(tlst, 4));
    tykk = tyb + 1j*D.branch(tlst, 5)/2;
    pV   = zeros(nc, 1);
    pV(iV) = 1:nV;
    pP   = zeros(nc, 1);
    pP(iP) = nV + (1:nP);
    uP   = tu1(iP);
    uV   = find(hasV(dono));
    uF   = find(hasP(dono));

    % Valores iniciais (ctrl(j).a0 e .f0 opcionais: partida na solucao anterior)
    for j = 1:nc
        if isfield(ctrl, 'a0') && ~isempty(ctrl(j).a0)
            ta(j) = ctrl(j).a0;
        end

        if isfield(ctrl, 'f0') && ~isempty(ctrl(j).f0)
            tfs(j) = ctrl(j).f0;
        end
    end


    %% c) Incognitas e Partida Plana
    nr = setdiff((1:nb).', ref);
    m  = numel(nr);
    V  = ones(nb, 1);
    V(pv)  = Vesp(pv);
    V(ref) = Vesp(ref);

    if nargin >= 6 && ~isempty(Vini)
        V      = Vini;
        V(pv)  = Vesp(pv).*V(pv)./abs(V(pv));
        V(ref) = Vesp(ref);
    end
    df = 0;
    lin = [2*nr-1; 2*nr];

    if F.ativo
        lin = [lin; 2*ref-1];
    end

    posn = zeros(nb, 1);
    posn(nr) = 1:m;
    col0 = 2*m + double(F.ativo);



    %% ____________________________________________________________________
    %%
    %%                          2. ITERACOES
    %% ____________________________________________________________________
    info.conv = false;
    info.a    = ta;
    info.f    = tfs;

    for it = 1:itmax

        %% a) Desbalancos
        if nc > 0
            tar = ta(dono);
            tfr = tfs(dono);
            Y   = YbusT(D, tlst, tar, tfr);
        end

        I  = Y*V;
        S  = V.*conj(I);
        Pa = real(Sesp) - Kf*df;
        F_ = zeros(2*nb, 1);

        % i. Barras PQ, PV e V-theta
        F_(1:2:end) = real(S) - Pa;
        F_(2:2:end) = imag(S - Sesp);
        F_(2*pv)    = abs(V(pv)).^2 - Vesp(pv).^2;

        % ii. Baterias (carga da barra com amortecimento: Sc = Sesp - K*df)
        Sc = Sesp(kb) - Kf(kb)*df;
        Sb = S(kb) - Sc;
        Ib = I(kb) - conj(Sc./V(kb));
        F1 = real(Sb) - (P0 - Kb*df);
        F1(prQ) = imag(Sb(prQ)) - Qbt(prQ);
        F2 = abs(Ib).^2 - Imax.^2;
        F2(gfm) = abs(V(kb(gfm))).^2 - (Vr(gfm) - kq(gfm).*imag(Sb(gfm))).^2;

        % Prioridade de V: linha 1 e o estatismo Q-V, e linha 2, |I_b| = Imax
        F1(prV) = abs(V(kb(prV))).^2 - (Vr(prV) - kq(prV).*imag(Sb(prV))).^2;
        % Tensao interna E = V_k + Zs*I_b no limite (GFM) ou prioridade de E
        % (CL com P reduzido): |E|^2 = Emax^2
        Eb = V(kb) + Zs.*Ib;
        F2(elm) = abs(Eb(elm)).^2 - Emx(elm).^2;
        % Regime de interseccao (CL com |E| = Emax): linha 1 e |E|^2 - Emax^2
        F1(prE) = abs(Eb(prE)).^2 - Emx(prE).^2;
        F_(2*kb-1) = F1;
        F_(2*kb) = F2;

        Fr = F_(lin);

        if nc > 0
            tT   = tar.*exp(1j*tfr);
            tYkk = tykk./tar.^2;
            tYkm = -tyb./conj(tT);
            tYmk = -tyb./tT;
            tIk  = tYkk.*V(tkf) + tYkm.*V(tkm);
            tPkm = real(V(tkf).*conj(tIk));
            Fr   = [Fr; abs(V(tcb(iV))).^2 - tVc(iV).^2; tPkm(uP) - tpsp(iP)];
        end
        info.erro = max(abs(Fr));

        if info.erro < tol
            info.conv = true;
            break
        end


        %% b) Jacobiano Analitico Esparso (derivadas em e = Re V, f = Im V e df)
        dg  = @(x) spdiags(x, 0, nb, nb);
        dSe = dg(conj(I)) + dg(V)*conj(Y);
        dSf = 1j*dg(conj(I)) - 1j*dg(V)*conj(Y);

        % i. Linhas de P (impares) e Q (pares), intercaladas
        pr  = zeros(2*nb, 1);
        pr(1:2:end) = 1:nb;
        pr(2:2:end) = nb + (1:nb);
        Je  = [real(dSe); imag(dSe)];
        Jf  = [real(dSf); imag(dSf)];
        Je  = Je(pr, :);
        Jf  = Jf(pr, :);
        Jd  = zeros(2*nb, 1);
        Jd(1:2:end) = Kf;

        % ii. Linhas de |V|^2 das barras PV
        npv = numel(pv);
        Je(2*pv, :) = sparse(1:npv, pv, 2*real(V(pv)), npv, nb);
        Jf(2*pv, :) = sparse(1:npv, pv, 2*imag(V(pv)), npv, nb);

        % iii. Linhas das baterias
        for i = 1:nbt
            k = kb(i);
            Jd(2*k-1) = Kb(i) + Kf(k);

            % Prioridade de Q: linha 1 e Q_b
            if prQ(i)
                Jd(2*k-1) = 0;
                Je(2*k-1, :) = imag(dSe(k, :));
                Jf(2*k-1, :) = imag(dSf(k, :));
            end

            % Prioridade de V: linha 1 e |V|^2 - (Vref - kq*Q_b)^2
            if prV(i)
                Jd(2*k-1) = 0;
                c  = 2*kq(i)*(Vr(i) - kq(i)*imag(Sb(i)));
                re1 = c*imag(dSe(k, :));
                rf1 = c*imag(dSf(k, :));
                re1(k) = re1(k) + 2*real(V(k));
                rf1(k) = rf1(k) + 2*imag(V(k));
                Je(2*k-1, :) = re1;
                Jf(2*k-1, :) = rf1;
            end

            if gfm(i)
                % |V|^2 - (Vref - kq*Q_b)^2, com dQ_b = Im(dS_k)
                c  = 2*kq(i)*(Vr(i) - kq(i)*imag(Sb(i)));
                re = c*imag(dSe(k, :));
                rf = c*imag(dSf(k, :));
                re(k) = re(k) + 2*real(V(k));
                rf(k) = rf(k) + 2*imag(V(k));
            else
                % |I_b|^2, com I_b = I_k - conj(Sc_k/V_k), Sc_k = Sesp_k - K_k*df
                cc  = conj(Sc(i))/conj(V(k))^2;
                dIe = Y(k, :) + sparse(1, k, cc, 1, nb);
                dIf = 1j*Y(k, :) + sparse(1, k, -1j*cc, 1, nb);
                re  = 2*real(conj(Ib(i))*dIe);
                rf  = 2*real(conj(Ib(i))*dIf);
            end

            Je(2*k, :) = re;
            Jf(2*k, :) = rf;

            % Derivada em df: so a corrente da carga amortecida (modo CL)
            if gfm(i)
                Jd(2*k) = 0;
            else
                Jd(2*k) = 2*real(conj(Ib(i))*Kf(k)/conj(V(k)));
            end
        end

        % Linhas de |E|^2 (GFM no limite de tensao interna): substituem as do Q-V
        for i = find(elm | prE).'
            k   = kb(i);
            cc  = conj(Sc(i))/conj(V(k))^2;
            dIe = Y(k, :) + sparse(1, k, cc, 1, nb);
            dIf = 1j*Y(k, :) + sparse(1, k, -1j*cc, 1, nb);
            dEe = Zs(i)*dIe + sparse(1, k, 1, 1, nb);
            dEf = Zs(i)*dIf + sparse(1, k, 1j, 1, nb);
            re  = 2*real(conj(Eb(i))*dEe);
            rf  = 2*real(conj(Eb(i))*dEf);
            dd  = 2*real(conj(Eb(i))*Zs(i)*Kf(k)/conj(V(k)));

            if prE(i)
                Je(2*k-1, :) = re;
                Jf(2*k-1, :) = rf;
                Jd(2*k-1)    = dd;
            else
                Je(2*k, :) = re;
                Jf(2*k, :) = rf;
                Jd(2*k)    = dd;
            end
        end

        J = [Je(lin, nr), Jf(lin, nr)];

        if F.ativo
            J = [J, sparse(Jd(lin))];
        end

        % iv. Colunas do tap e da fase e linhas de controle
        if nc > 0
            % Derivadas das correntes dos ramos controlados em relacao a a e fase
            dIk_a = (-2*tYkk./tar).*V(tkf) + (-tYkm./tar).*V(tkm);
            dIm_a = (-tYmk./tar).*V(tkf);
            dIk_f = 1j*tYkm.*V(tkm);
            dIm_f = -1j*tYmk.*V(tkf);
            ja    = pV(dono(uV));
            jf    = pP(dono(uF));
            dIc   = sparse([tkf(uV); tkm(uV); tkf(uF); tkm(uF)], ...
                           [ja; ja; jf; jf], ...
                           [dIk_a(uV); dIm_a(uV); dIk_f(uF); dIm_f(uF)], nb, nct);
            dSc   = dg(V)*conj(dIc);
            Ja    = zeros(2*nb, nct);
            Ja(1:2:end, :) = real(full(dSc));
            Ja(2:2:end, :) = imag(full(dSc));
            Ja(2*pv, :)    = 0;
            dIcf  = full(dIc);
            dScf  = full(dSc);

            for i = 1:nbt
                k = kb(i);
                c = 2*kq(i)*(Vr(i) - kq(i)*imag(Sb(i)));

                if prQ(i)
                    Ja(2*k-1, :) = imag(dScf(k, :));
                elseif prV(i)
                    Ja(2*k-1, :) = c*imag(dScf(k, :));
                else
                    Ja(2*k-1, :) = real(dScf(k, :));
                end

                if gfm(i)
                    Ja(2*k, :) = c*imag(dScf(k, :));
                else
                    Ja(2*k, :) = 2*real(conj(Ib(i))*dIcf(k, :));
                end
            end

            for i = find(elm).'
                k = kb(i);
                Ja(2*k, :) = 2*real(conj(Eb(i))*Zs(i)*dIcf(k, :));
            end

            % Linhas de controle: |Vc|^2 e P_km
            Jc = zeros(nV + nP, col0 + nct);

            for q = 1:nV
                b_ = tcb(iV(q));

                if posn(b_) > 0
                    Jc(q, posn(b_))     = 2*real(V(b_));
                    Jc(q, m + posn(b_)) = 2*imag(V(b_));
                end
            end

            for q = 1:nP
                j  = iP(q);
                u  = uP(q);
                k_ = tkf(u);
                m_ = tkm(u);
                Vk = V(k_);
                Vm_ = V(m_);

                if posn(k_) > 0
                    Jc(nV+q, posn(k_))     = real(conj(tIk(u))) + real(Vk*conj(tYkk(u)));
                    Jc(nV+q, m + posn(k_)) = real(1j*conj(tIk(u)) - 1j*Vk*conj(tYkk(u)));
                end

                if posn(m_) > 0
                    Jc(nV+q, posn(m_))     = real(Vk*conj(tYkm(u)));
                    Jc(nV+q, m + posn(m_)) = real(-1j*Vk*conj(tYkm(u)));
                end

                if hasV(j)
                    Jc(nV+q, col0 + pV(j)) = real(Vk*conj(-2*tYkk(u)/tar(u)*Vk - tYkm(u)/tar(u)*Vm_));
                end

                Jc(nV+q, col0 + pP(j)) = real(Vk*conj(1j*tYkm(u)*Vm_));
            end

            J = [J, sparse(Ja(lin, :)); sparse(Jc)];
        end


        %% c) Atualizacao
        dx = -J\Fr;
        V(nr) = V(nr) + dx(1:m) + 1j*dx(m+1:2*m);

        if F.ativo
            df = df + dx(2*m+1);
        end

        if nc > 0
            ta(iV)  = ta(iV) + dx(col0 + pV(iV));
            tfs(iP) = tfs(iP) + dx(col0 + pP(iP));
        end
    end

    info.it = it;
    info.a  = ta;
    info.f  = tfs;

end
