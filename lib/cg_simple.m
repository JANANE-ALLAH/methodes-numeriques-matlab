function [x,h] = cg_simple(A,b,tol)
% Gradient conjugue ; h = residu relatif a chaque iteration.
n = numel(b); x = zeros(n,1); r = b; p = r; rr = r'*r; nb = norm(b); h = 1;
for k = 1:n
  Ap = A*p; a = rr/(p'*Ap); x = x + a*p; r = r - a*Ap; rn = r'*r;
  h(end+1) = sqrt(rn)/nb; %#ok<AGROW>
  if h(end) < tol, break, end
  p = r + (rn/rr)*p; rr = rn;
end
end
