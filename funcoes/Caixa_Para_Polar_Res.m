%% Caixa_Para_Polar_Res.m
% Converte uma caixa [Xl, Xh] do vetor x = [Vr; Vm; Q_PV] (barras nao
% referencia) em intervalos de |V| e theta de todas as barras. A barra de
% referencia e as barras PV mantem |V| nominal.
%
%   res = Caixa_Para_Polar_Res(C, Xl, Xh)
%
% Saida : res = [mlo mhi alo ahi] (nb x 4)
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function res = Caixa_Para_Polar_Res(C, Xl, Xh)

    %% a) Caixa retangular de todas as barras
    m       = C.m;
    nr      = C.nr;
    V0      = C.V0;
    rlo     = real(V0);
    rhi     = real(V0);
    ilo     = imag(V0);
    ihi     = imag(V0);
    rlo(nr) = Xl(1:m);
    rhi(nr) = Xh(1:m);
    ilo(nr) = Xl(m+1:2*m);
    ihi(nr) = Xh(m+1:2*m);


    %% b) Conversao polar; modulo fixo nas barras PV
    [ml, mh, al, ah] = Caixa_Polar(rlo, rhi, ilo, ihi);
    ml(C.ePV)        = abs(V0(C.ePV));
    mh(C.ePV)        = abs(V0(C.ePV));
    res              = [ml mh al ah];
end
