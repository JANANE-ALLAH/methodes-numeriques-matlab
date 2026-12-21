function w = fdweights(xi,x0,m)
% Poids w tels que sum(w.*f(xi)) approche f^(m)(x0) (derivee d'ordre m) : conditions de Taylor.
n = numel(xi); A = zeros(n); for k = 0:n-1, A(k+1,:) = (xi(:)'-x0).^k/factorial(k); end
rhs = zeros(n,1); rhs(m+1) = 1; w = (A\rhs)';
end
