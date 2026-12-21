function [x,it,hist] = newton_sys(F,J,x0,tol,nmax,amorti)
% Newton multivarie (J : handle du jacobien creux). Option : amortissement par retour arriere.
if nargin < 4, tol = 1e-10; end, if nargin < 5, nmax = 50; end, if nargin < 6, amorti = false; end
x = x0; f = F(x); r0 = norm(f); hist = r0; it = 0;
while norm(f) > tol*r0 && it < nmax
  d = -J(x)\f; t = 1;
  if amorti, while norm(F(x+t*d)) >= norm(f) && t > 1e-6, t = t/2; end, end
  x = x + t*d; f = F(x); it = it + 1; hist(end+1) = norm(f); %#ok<AGROW>
end
if norm(f) > tol*r0, it = -1; end
end
