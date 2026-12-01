% HPFpq_cargas.m
% Copia do HPFpq.m original (IHELM, Lima et al., EPSR 226, 2024) com UMA
% alteracao: a incerteza (a_inf, b_sup) so e aplicada as barras marcadas
% em "mask" (cargas PQ), em vez de todas as barras. Assim o IHELM original
% usa o mesmo modelo de incerteza dos demais metodos deste pacote.
% Requer o INTLAB (midrad, infsup, inf, sup, mid).
% Linhas alteradas: Pbus e Qbus (marcadas com "ALTERADO").
function [VV1I, Vh, k, delS, Scal, tensao_Intv_min, tensao_Intv_max] =...
    HPFpq_cargas(Ybus, Sbus, V0, ref, tol, a_inf, b_sup, bus, FC, baseMVA, gen, controle, mask)

fcon         = @(v,w) -diag((v(:,2:end))*fliplr((w)).')./(v(:,1));


%% TRANSFORMANDO TODAS AS BARRAS EM PQ E SLACK
n            = length(Sbus);
pq           = setdiff((1:n),ref);


%% MATRIZ Y
Y1           = Ybus;
Ysh          = sum(Ybus.').';
Ytr          = Y1 - diag(Ysh);

Ytr(ref,:)   = 0;
Ytr(ref,ref) = 1;


%% DEFININDO O FATOR DE CORRECAO PARA OS LIMITES SUPERIORES E INFERIORES
raio         = ((a_inf + b_sup)/2) - a_inf;
%Fat_cor      = (2 -1) * raio;         %Adotei um valor um pouco MAIOR que sqrt(2)
%Fat_cor      = (sqrt(2) - 1) * raio;
%Fat_cor      = - 0.043 + (abs(Sbus) - 1) * raio;
Fat_cor      = 0;


%% VARIAVEIS INTERVALARES
%is           = infsup(a_inf - Fat_cor,b_sup + Fat_cor);
if controle == 0
    iz           = midrad(1, 0);
    is           = midrad(1, raio + Fat_cor);
end

if controle == 1            %Melhora o reativo
     iz          = midrad(1, 0.000);
     is          = midrad(1, raio + Fat_cor + 0.000);
end


%% ADICIONANDO INCERTEZA NA CARGA E GERACAO
Sbus(ref)    = 0;
% ALTERADO
Pbus         = real(Sbus) + mask.*(is - 1).*real(Sbus);
% ALTERADO
Qbus         = imag(Sbus) + mask.*(is - 1).*imag(Sbus);

Sbus(ref)    = 0;
Sbus         = Pbus + j*Qbus;


%% INITIAL GERM SOLUTION
Vh           = iz*ones(n,1);
W(:,1)       = 1./Vh;
k            = 2;
delS         = 1;


%% RECURSAO
while (delS>tol)&&(k<200)

    if (k==2)
        PQ0      = mid(conj(Sbus)-Ysh);                             %pq bus
        PQ0(ref) = V0(ref) - 1;                                     %slack bus
    else
        PQ0      = conj(Sbus.*mid(W(:,k-1))) - Ysh.*mid(Vh(:,k-1)); %pq bus
        PQ0(ref) = 0;                                               %slack bus
    end

    Vh(:,k)      = inv(Ytr)*PQ0;                                    %V(s) coeffieients
    W(:,k)       = (fcon(Vh,W));                                    %reciprocal of polynomial V(s)
    k            = k + 1;

    VV1I          = sum(Vh.').';                                    %Bus voltage from V(s)
    Scal         = VV1I.*conj(Ybus*VV1I);                           %calculated bus power
    delS         = max(abs(mid(Sbus(pq)) - mid(Scal(pq))));         %tolerance check;

end


%% APROXIMACAO DE PADE DIAGONAL (L = M)
%% Minimo
num_termos                   = k - 1;                   %Primeiro termo nao faz parte do Pade visto que vale 1+j0 em todos os barramentos
Nbarra                       = length(Ybus);
tensao_Intv_min              = is.*zeros(Nbarra,1);
for termo = 1:length(Sbus)
    tensao_Intv_min(termo,1) = pade(inf(Vh(termo,:)'), num_termos);
end
tensao_Intv_min(ref,1)       = bus(ref,8);              %Tensao da barra slack e fixa


%% Maximo
num_termos                   = k - 1;
tensao_Intv_max              = is.*zeros(Nbarra,1);
for termo = 1:length(Sbus)
    tensao_Intv_max(termo,1) = pade(sup(Vh(termo,:)'), num_termos);
end
tensao_Intv_max(ref,1)       = bus(ref,8);

end 