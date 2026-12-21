% Chapitre 14 : verification, validation, extrapolation de Richardson
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% valeurs de T(a/2,a/4) sur trois maillages emboites (plaque chauffee du chapitre 11)
f = [170.10226391 171.01105862 171.26218638]; r = 2; Tex = 171.348181;
p = log(abs(f(2)-f(1))/abs(f(3)-f(2)))/log(r); fext = f(3) + (f(3)-f(2))/(r^p-1);
fprintf('ordre observe p = %.3f ; extrapolation de Richardson = %.4f (exacte %.4f ; erreur %.2e contre %.2e sur la grille fine)\n', p, fext, Tex, abs(fext-Tex), abs(f(3)-Tex));
e21 = abs((f(3)-f(2))/f(3)); Fs = 1.25; gci = Fs*e21/(r^p-1);
fprintf('GCI (grille fine) = %.4f %% ; erreur vraie relative = %.4f %%\n', 100*gci, 100*abs(f(3)-Tex)/Tex);
fext2 = f(3) + (f(3)-f(2))/(r^2-1); fprintf('extrapolation avec p=2 impose : %.4f (erreur %.2e)\n', fext2, abs(fext2-Tex));
% --- test de piece (patch test) : u = 3x + 2y + 1 doit etre reproduite exactement sur un maillage deforme
rng(3); [pp,t] = mesh_tri(1,1,6,6); h = 1/6; bd = pp(:,1)<1e-12|pp(:,1)>1-1e-12|pp(:,2)<1e-12|pp(:,2)>1-1e-12; pp(~bd,:) = pp(~bd,:) + 0.3*h*(2*rand(nnz(~bd),2)-1);
[K,F] = fem2d_p1(pp,t,1,@(x,y) 0*x); ue = 3*pp(:,1)+2*pp(:,2)+1; in = find(~bd); u = ue; u(in) = K(in,in)\(F(in)-K(in,find(bd))*ue(bd));
fprintf('test de piece sur maillage deforme : erreur max = %.2e\n', max(abs(u-ue)));
% --- une erreur d implementation que le test d ordre detecte : condition de Neumann d ordre 1 au lieu de 2 (cf chapitre 7)
Ns = [20 40 80 160]; e1 = zeros(size(Ns)); e2 = e1;
for j = 1:numel(Ns)
  N = Ns(j); h = 1/N; x = (1:N)'*h; ue1 = sin(pi*x/2); fr = (pi/2)^2*ue1; K = spdiags([-ones(N,1) 2*ones(N,1) -ones(N,1)],-1:1,N,N)/h^2;
  K1 = K; K1(N,N-1) = -1/h; K1(N,N) = 1/h; b1 = fr; b1(N) = 0; e1(j) = max(abs(K1\b1-ue1)); K2 = K; K2(N,N-1) = -2/h^2; e2(j) = max(abs(K2\fr-ue1));
end
fprintf('ordre observe schema correct : %s ; schema fautif : %s\n', sprintf('%.2f ',log2(e2(1:end-1)./e2(2:end))), sprintf('%.2f ',log2(e1(1:end-1)./e1(2:end))));
% --- conservation globale : somme des reactions nodales (plaque, 16x16)
[pp,t] = mesh_tri(0.3,0.3,16,16); [K,F] = fem2d_p1(pp,t,45,@(x,y) 0*x); n = size(pp,1); Tv = 20*ones(n,1); Tv(pp(:,2)<1e-12) = 300; fx = find(pp(:,1)<1e-12|pp(:,1)>0.3-1e-12|pp(:,2)<1e-12|pp(:,2)>0.3-1e-12); in = setdiff(1:n,fx);
T = Tv; T(in) = K(in,in)\(F(in)-K(in,fx)*Tv(fx)); Rr = K*T-F; fprintf('somme des reactions = %.2e W/m (somme des |R| = %.2e)\n', sum(Rr), sum(abs(Rr)));
% --- exercices
r1 = [1.2 1.05 1.0125]; p1 = log2((r1(1)-r1(2))/(r1(2)-r1(3))); fprintf('Ex1 ordre : %.3f ; extrapolation %.5f\n', p1, r1(3)+(r1(3)-r1(2))/(2^p1-1));
fprintf('Ex2 GCI : 1.25*|(f3-f2)/f3|/(2^p-1) avec p=2 : %.4f %%\n', 100*1.25*abs((r1(3)-r1(2))/r1(3))/3);
