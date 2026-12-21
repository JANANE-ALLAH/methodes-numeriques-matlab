function [x,u,errL2,errH1,errmax] = fem1d_bar(N,p,fl,ue,due,Tmax)
% Elements finis 1D de degre p (1 ou 2) pour -u'' = f sur [0,1], u(0)=0, u(1)=0.
% fl : f(x) ; ue,due : solution exacte et sa derivee ; retourne les erreurs L2, H1 (semi-norme) et nodale.
h = 1/N; nn = p*N+1; x = linspace(0,1,nn)'; [xg,wg] = gauss_leg(5);
if p == 1, Sh = @(s) [(1-s)/2 (1+s)/2]; dSh = @(s) [-0.5*ones(size(s)) 0.5*ones(size(s))];
else, Sh = @(s) [s.*(s-1)/2 1-s.^2 s.*(s+1)/2]; dSh = @(s) [s-0.5 -2*s s+0.5]; end
K = sparse(nn,nn); F = zeros(nn,1);
for e = 1:N
  dof = (e-1)*p+(1:p+1); xa = (e-1)*h; xq = xa + (xg+1)*h/2;
  N1 = Sh(xg); dN = dSh(xg)*2/h; Ke = (dN'*(wg.*dN))*h/2; Fe = (N1'*(wg.*fl(xq)))*h/2;
  K(dof,dof) = K(dof,dof) + Ke; F(dof) = F(dof) + Fe;
end
u = zeros(nn,1); in = 2:nn-1; u(in) = K(in,in)\F(in);
errL2 = 0; errH1 = 0; [xg2,wg2] = gauss_leg(6);
for e = 1:N
  dof = (e-1)*p+(1:p+1); xq = (e-1)*h + (xg2+1)*h/2; ue_h = Sh(xg2)*u(dof); due_h = (dSh(xg2)*2/h)*u(dof);
  errL2 = errL2 + sum(wg2.*(ue_h-ue(xq)).^2)*h/2; errH1 = errH1 + sum(wg2.*(due_h-due(xq)).^2)*h/2;
end
errL2 = sqrt(errL2); errH1 = sqrt(errH1); errmax = max(abs(u(1:p:end)-ue(x(1:p:end))));   % aux sommets
end
