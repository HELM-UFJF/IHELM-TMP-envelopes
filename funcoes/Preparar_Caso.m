%% Preparar_Caso.m
% Prepara os dados de um sistema para os estudos de incerteza.
%
%   C = Preparar_Caso(nome, fc)
%
% Entradas
%   nome : nome da funcao do caso (ex.: 'case14', 'case6_ql')
%   fc   : fator de carregamento (multiplica as cargas ativa e reativa)
%
% Saida (campos da estrutura C)
%   D    : dados do caso (Prepara_dados)
%   nb   : numero de barras
%   ref  : barra de referencia (V-theta)
%   pv   : barras PV
%   nr   : barras nao referencia
%   m    : numero de barras nao referencia
%   ePV  : vetor logico (nb x 1) das barras PV
%   ul   : barras de carga incertas (PQ com injecao liquida de potencia
%          ativa negativa)
%   mu   : numero de barras incertas
%   cu   : posicao das barras incertas dentro de nr
%   unc  : vetor logico (nb x 1) das barras incertas
%   Y    : matriz de admitancia nodal (cheia)
%   V0   : solucao nominal (HELM canonico com Wynn)
%   S0   : injecao de potencia calculada no caso nominal
%
% Modelo de incerteza: apenas as cargas das barras PQ variam, por um fator
% lambda em [1-d, 1+d] aplicado a potencia complexa (fator de potencia
% constante). Geradores PV tem potencia ativa despachada e modulo de
% tensao fixos; a barra de referencia tem tensao fixa.
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
function C = Preparar_Caso(nome, fc)

    %% a) Dados do caso
    D       = Prepara_dados(feval(nome), fc);
    nb      = D.nb;
    ref     = D.ref;
    pv      = D.pv(:);
    nr      = setdiff((1:nb)', ref);
    ePV     = false(nb, 1);
    ePV(pv) = true;


    %% b) Barras de carga incertas
    ul      = nr(real(D.Sesp(nr)) < 0 & ~ePV(nr));
    cu      = find(ismember(nr, ul));
    unc     = false(nb, 1);
    unc(ul) = true;


    %% c) Caso nominal (HELM/TMP com Wynn)
    % a recursao TMP e usada no caso se a serie nominal converge; caso
    % contrario o caso inteiro usa a convolucao canonica (D.tmp = false)
    F          = struct('ativo', false, 'K', zeros(nb, 1));
    bat        = struct('barra', {}, 'modo', {});
    D.tmp      = true;
    [~, ~, io] = HELMF_Nucleo(D, F, bat, 1e-12, 300, 15);
    D.tmp      = logical(io.conv);
    V0 = Resolve_HELM(D, D.Sesp);
    Y  = full(YbusT(D, [], [], []));
    S0 = V0 .* conj(Y * V0);


    %% d) Saida
    C.D   = D;
    C.nb  = nb;
    C.ref = ref;
    C.pv  = pv;
    C.nr  = nr;
    C.m   = numel(nr);
    C.ePV = ePV;
    C.ul  = ul;
    C.mu  = numel(ul);
    C.cu  = cu;
    C.unc = unc;
    C.Y   = Y;
    C.V0  = V0;
    C.S0  = S0;
end
