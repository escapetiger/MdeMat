function S = euler_knopp(a,N,pe)
    S = 0;
    for k = 0:N
        for j = 0:k
            b = binom(k,j);
            u = pe.^j;
            v = (-1).^(k-j).*a(k-j);
            S = S+b*u*v/(1+pe)^(k+1);
        end
    end
end
