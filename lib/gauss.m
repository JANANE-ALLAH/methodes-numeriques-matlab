function [x,flops] = gauss(A,b,pivot)
% Elimination de Gauss (pivot partiel si pivot=true), puis remontee.
n = size(A,1); flops = 0;
for k = 1:n-1
  if pivot
    [~,i] = max(abs(A(k:n,k))); i = i+k-1;
    if i ~= k, A([k i],:) = A([i k],:); b([k i]) = b([i k]); end
  end
  for i = k+1:n
    m = A(i,k)/A(k,k);
    A(i,k:n) = A(i,k:n) - m*A(k,k:n); b(i) = b(i) - m*b(k);
    flops = flops + 1 + 2*(n-k+1) + 2;
  end
end
x = zeros(n,1);
for i = n:-1:1
  x(i) = (b(i) - A(i,i+1:n)*x(i+1:n))/A(i,i); flops = flops + 2*(n-i) + 1;
end
end
