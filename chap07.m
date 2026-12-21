% Chapitre 7 : differences finies, probleme stationnaire
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% --- poids par les developpements de Taylor
h = 0.1;
fprintf('avant 2 pts  : %s /h\n', mat2str(fdweights([0 h],0,1)*h,6));
fprintf('avant 3 pts  : %s /h\n', mat2str(fdweights([0 h 2*h],0,1)*h,6));
fprintf('centre 3 pts : %s /h\n', mat2str(fdweights([-h 0 h],0,1)*h,6));
fprintf('2e derivee 3 : %s /h^2\n', mat2str(fdweights([-h 0 h],0,2)*h^2,6));
fprintf('2e derivee 5 : %s /(12h^2) -> %s\n', mat2str(fdweights((-2:2)*h,0,2)*12*h^2,6), '');
fprintf('4e derivee 5 : %s /h^4\n', mat2str(fdweights((-2:2)*h,0,4)*h^4,6));
f = @exp; x0 = 0.5; schemas = {[0 1],[0 1 2],[-1 1],[-2 -1 1 2]}; nomS = {'avant 2 pts','avant 3 pts','centre 3 pts','centre 5 pts'};
for s = 1:4
  e = zeros(1,4); hh = 0.1./2.^(0:3); for j = 1:4, wi = fdweights(schemas{s}*hh(j),0,1); if s==4, wi = fdweights([-2 -1 0 1 2]*hh(j),0,1); xx = x0+[-2 -1 0 1 2]*hh(j); else, xx = x0+schemas{s}*hh(j); end, e(j) = abs(sum(wi.*f(xx))-exp(x0)); end
  fprintf('%-13s erreurs %s ordres %s\n', nomS{s}, sprintf('%.2e ',e), sprintf('%.2f ',log2(e(1:3)./e(2:4))));
end
% --- Poisson 1D : -u'' = pi^2 sin(pi x), u(0)=u(1)=0
Ns = [10 20 40 80 160]; e1 = zeros(size(Ns));
for j = 1:numel(Ns)
  N = Ns(j); h = 1/N; x = (1:N-1)'*h; K = spdiags([-ones(N-1,1) 2*ones(N-1,1) -ones(N-1,1)],-1:1,N-1,N-1)/h^2;
  u = K\(pi^2*sin(pi*x)); e1(j) = max(abs(u-sin(pi*x)));
end
fprintf('Poisson 1D erreurs %s ordres %s\n', sprintf('%.3e ',e1), sprintf('%.3f ',log2(e1(1:end-1)./e1(2:end))));
fprintf('  erreur attendue h^2 pi^2/12 : N=10 : %.3e (observe %.3e)\n', (1/10)^2*pi^2/12, e1(1));
% --- Neumann a droite : u = sin(pi x/2), u(0)=0, u'(1)=0, -u'' = (pi/2)^2 u
eN1 = zeros(size(Ns)); eN2 = zeros(size(Ns));
for j = 1:numel(Ns)
  N = Ns(j); h = 1/N; x = (1:N)'*h; ue = sin(pi*x/2); fr = (pi/2)^2*ue;
  K = spdiags([-ones(N,1) 2*ones(N,1) -ones(N,1)],-1:1,N,N)/h^2;
  K1 = K; K1(N,N-1) = -1/h; K1(N,N) = 1/h; b1 = fr; b1(N) = 0;          % u_N - u_{N-1} = 0 (ordre 1)
  u1 = K1\b1; eN1(j) = max(abs(u1-ue));
  K2 = K; K2(N,N-1) = -2/h^2; b2 = fr;                                  % noeud fictif u_{N+1}=u_{N-1} (ordre 2)
  u2 = K2\b2; eN2(j) = max(abs(u2-ue));
end
fprintf('Neumann ordre 1 : erreurs %s ordres %s\n', sprintf('%.3e ',eN1), sprintf('%.2f ',log2(eN1(1:end-1)./eN1(2:end))));
fprintf('Neumann noeud fictif : erreurs %s ordres %s\n', sprintf('%.3e ',eN2), sprintf('%.2f ',log2(eN2(1:end-1)./eN2(2:end))));
% --- Poisson 2D : u = sin(pi x) sin(2 pi y)
ms = [7 15 31 63 127]; e2 = zeros(size(ms)); cd2 = zeros(size(ms));
for j = 1:numel(ms)
  m = ms(j); h = 1/(m+1); [X,Y] = ndgrid((1:m)*h); ue = sin(pi*X).*sin(2*pi*Y);
  A = lap2d(m)/h^2; u = A\(5*pi^2*ue(:)); e2(j) = max(abs(u-ue(:))); cd2(j) = h;
end
fprintf('Poisson 2D (m=%s) erreurs %s ordres %s\n', mat2str(ms), sprintf('%.3e ',e2), sprintf('%.3f ',log2(e2(1:end-1)./e2(2:end))));
% --- poutre sur appuis simples : EI w'''' = q, w = sin(pi x), L=1, EI=1
Nb = [10 20 40 80 160]; eb = zeros(size(Nb)); cb = zeros(size(Nb));
for j = 1:numel(Nb)
  N = Nb(j); h = 1/N; n = N-1; x = (1:n)'*h; e = ones(n,1);
  A = spdiags([e -4*e 6*e -4*e e],-2:2,n,n); A(1,1) = 5; A(n,n) = 5; A = A/h^4;   % w_{-1}=-w_1 aux appuis
  w = A\(pi^4*sin(pi*x)); eb(j) = max(abs(w-sin(pi*x))); cb(j) = condest(A*h^4);
end
fprintf('Poutre erreurs %s ordres %s\n', sprintf('%.3e ',eb), sprintf('%.2f ',log2(eb(1:end-1)./eb(2:end))));
fprintf('Poutre cond (A h^4) %s ; rapport cond %.1f (16 attendu)\n', sprintf('%.3e ',cb), cb(end)/cb(end-1));
% fleche au milieu : q L^4/(...) pour charge uniforme : w(L/2) = 5 q L^4/(384 EI)
N = 20; h = 1/N; n = N-1; e = ones(n,1); A = spdiags([e -4*e 6*e -4*e e],-2:2,n,n); A(1,1) = 5; A(n,n) = 5; A = A/h^4; w = A\ones(n,1);
fprintf('charge uniforme N=20 : w(L/2)=%.8f ; exact 5/384=%.8f ; erreur relative %.2e\n', w(N/2), 5/384, abs(w(N/2)-5/384)/(5/384));
fig = figure; hN = 1./Ns; loglog(hN,e1,'k-o',hN,eN1,'r-s',hN,eN2,'b-d',1./(ms+1),e2,'m-^',1./Nb,eb,'g-v','MarkerSize',4,'LineWidth',1); hold on;
loglog(hN,0.5*hN,'k:',hN,0.8*hN.^2,'k:'); grid on; xlabel('pas h'); ylabel('erreur maximale');
legend('Poisson 1D','Neumann, ordre 1','Neumann, nœud fictif','Poisson 2D','poutre','pentes 1, 2','Location','southeast');
sauver(fig,'ch07_ordres',6.4);
% --- exercices
fprintf('Ex1 poids 3 pts avant : %s ; erreur pour f=x^3 en 0 : %s\n', mat2str(fdweights([0 1 2],0,1),6), mat2str(sum(fdweights([0 1 2],0,1).*[0 1 8])));
fprintf('Ex2 -u''''=1 u(0)=u(1)=0 N=4 : %s ; exact x(1-x)/2 aux noeuds : %s\n', mat2str((spdiags([-ones(3,1) 2*ones(3,1) -ones(3,1)],-1:1,3,3)*16\ones(3,1))',6), mat2str(((1:3)/4.*(1-(1:3)/4)/2),6));
fprintf('Ex3 erreur de consistance de [1 -2 1]/h^2 sur x^4 en x=1 (h=0.1) : %.5f (h^2 f''''''''/12 = %.5f)\n', (fdweights([0.9 1 1.1],1,2)*[0.9 1 1.1].^4')-12, 0.1^2*24/12);
% ===== complements : grille non uniforme
fprintf('--- complements ch07 ---\n');
x0 = 0.5; hh = 0.1./2.^(0:3); e_naif = zeros(size(hh)); e_tay = e_naif;
for j = 1:numel(hh), h = hh(j); xs = x0 + [-h 0 2*h]; w = fdweights(xs,x0,1);
  e_naif(j) = abs((exp(xs(3))-exp(xs(1)))/(xs(3)-xs(1)) - exp(x0)); e_tay(j) = abs(sum(w.*exp(xs)) - exp(x0)); end
fprintf('grille non uniforme (-h,0,2h) : formule centree naive erreurs %s ordres %s ; poids de Taylor erreurs %s ordres %s ; poids pour h=0.1 : %s\n', sprintf('%.2e ',e_naif), sprintf('%.2f ',log2(e_naif(1:end-1)./e_naif(2:end))), sprintf('%.2e ',e_tay), sprintf('%.2f ',log2(e_tay(1:end-1)./e_tay(2:end))), mat2str(fdweights(x0+[-0.1 0 0.2],x0,1)*0.1,5));
