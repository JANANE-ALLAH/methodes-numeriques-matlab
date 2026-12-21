function [x,h] = pcg_ic(A,b,L,tol)
% Gradient conjugue preconditionne par M = L*L' (Cholesky incomplet).
[x,~,~,~,rv] = pcg(A,b,tol,2000,L,L'); h = rv'/norm(b);
end
