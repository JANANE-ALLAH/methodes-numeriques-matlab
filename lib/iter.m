function [x,h] = iter(A,b,type,w,tol)
% Jacobi ('J'), Gauss-Seidel ('GS') ou SOR (type 'SOR', facteur w) depuis x=0.
% h = historique du residu relatif ||b-Ax||/||b||.
A = sparse(A); n = size(A,1); x = zeros(n,1); nb = norm(b); h = 1;
D = diag(diag(A)); E = -tril(A,-1); F = -triu(A,1);
switch type
  case 'J',   M = D;       N = E+F;
  case 'GS',  M = D-E;     N = F;
  case 'SOR', M = D/w - E; N = F + (1/w-1)*D;
end
for k = 1:50000
  x = M\(b + N*x); h(end+1) = norm(b-A*x)/nb; %#ok<AGROW>
  if h(end) < tol, break, end
end
end
