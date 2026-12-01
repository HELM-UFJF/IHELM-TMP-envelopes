% JMJ

function [tensao] = pade(termo, num_termos)
    if mod(num_termos,2) == 0
        num_termos = num_termos - 1;
    end

    serie  = termo(1:num_termos);
    L      = fix((length(serie)-1)/2);      %L sempre e um inteiro par
    mat_c  = zeros(L,L);

    for aux = 1:L
        for n = aux:L+aux-1
            mat_c(aux,n-aux+1) = serie(n+1);
        end
    end

    % POLOS
    vec_b = -linsolve(mat_c,serie(L+2:length(serie)));      %Resolvendo o sistema linear
    bm    = ones(L+1,1);
    for aux = 1:L
        bm(aux+1) = vec_b(L-aux+1);
    end

    % ZEROS
    am    = zeros(L+1,1);
    am(1) = serie(1);
    for n = 1:L+1
        aux = 0;
        for auxiliar = 1:n
           aux = aux + serie(auxiliar)*bm(n-auxiliar+1);
        end
        am(n) = aux;
    end

    for nn=1:length(am)
        am(nn) = am(nn)*1.^nn;
        bm(nn) = bm(nn)*1.^nn;
    end


    % Computando Tensoes
    tensao = conj(sum(am)/sum(bm));

end