% Chapitre 3 : methodes iteratives
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% --- Laplacien 1D, n=50 : rayons spectraux et nombre d'iterations
n = 50; K = full(spdiags([-ones(n,1) 2*ones(n,1) -ones(n,1)],-1:1,n,n)); b = ones(n,1)/(n+1)^2; xs = K\b;
D = diag(diag(K)); E = -tril(K,-1); Fm = -triu(K,1);
rJ = max(abs(eig(D\(E+Fm)))); rGS = max(abs(eig((D-E)\Fm))); wopt = 2/(1+sin(pi/(n+1)));
fprintf('n=%d rho_J=%.6f (cos pi/(n+1)=%.6f) rho_GS=%.6f (rho_J^2=%.6f) w_opt=%.4f\n', n, rJ, cos(pi/(n+1)), rGS, rJ^2, wopt);
Tsor = (D/wopt-E)\(Fm+(1/wopt-1)*D); fprintf('rho_SOR(w_opt)=%.6f (w_opt-1=%.6f)\n', max(abs(eig(Tsor))), wopt-1);
tol = 1e-8;
[~,hJ] = iter(K,b,'J',1,tol); [~,hG] = iter(K,b,'GS',1,tol); [~,hS] = iter(K,b,'SOR',wopt,tol);
[~,hC] = cg_simple(K,b,tol);
fprintf('iterations (n=%d, tol=1e-8) : Jacobi %d, Gauss-Seidel %d, SOR %d, CG %d\n', n, numel(hJ)-1, numel(hG)-1, numel(hS)-1, numel(hC)-1);
fprintf('previsions : Jacobi ln(tol)/ln(rho)=%.0f ; GS %.0f ; SOR %.0f\n', log(tol)/log(rJ), log(tol)/log(rGS), log(tol)/log(wopt-1));
% --- critere d'arret : ecart entre iterees contre erreur reelle (Jacobi, n=50)
x = zeros(n,1); for k = 1:30000, xn = D\(b+(E+Fm)*x); inc = norm(xn-x)/norm(xn); x = xn; if inc < 1e-6, break, end, end
fprintf('arret sur l ecart relatif 1e-6 : %d iterations, erreur reelle %.3e, 1/(1-rho)=%.0f\n', k, norm(x-xs)/norm(xs), 1/(1-rJ));
% --- Poisson 2D, m=30 : Jacobi, GS, SOR, CG, PCG(ichol)
m = 30; A = lap2d(m); N = m^2; b2 = ones(N,1); Af = full(A);
rJ2 = cos(pi/(m+1)); w2 = 2/(1+sin(pi/(m+1)));
[~,h1] = iter(Af,b2,'J',1,tol); [~,h2] = iter(Af,b2,'GS',1,tol); [~,h3] = iter(Af,b2,'SOR',w2,tol); [~,h4] = cg_simple(A,b2,tol);
Lic = ichol(A); [~,h5] = pcg_ic(A,b2,Lic,tol);
fprintf('Poisson 2D m=%d (N=%d) : Jacobi %d, GS %d, SOR(%.4f) %d, CG %d, PCG-IC(0) %d iterations ; rho_J=%.5f\n', m, N, numel(h1)-1, numel(h2)-1, w2, numel(h3)-1, numel(h4)-1, numel(h5)-1, rJ2);
fprintf('cond(A)=%.1f ; sqrt(cond)=%.1f\n', cond(Af), sqrt(cond(Af)));
fig = figure; semilogy(0:numel(h1)-1,h1/h1(1),'k-',0:numel(h2)-1,h2/h2(1),'b--',0:numel(h3)-1,h3/h3(1),'r-.',0:numel(h4)-1,h4/h4(1),'m-',0:numel(h5)-1,h5/h5(1),'g-','LineWidth',1.1);
xlim([0 3600]); ylim([1e-9 2]); xlabel('itération'); ylabel('résidu relatif'); grid on; legend('Jacobi','Gauss-Seidel','SOR optimal','CG','CG préconditionné','Location','northeast');
sauver(fig,'ch03_convergence',6.2);
% --- nombre d'iterations selon la taille (Poisson 2D)
for m = [10 20 40]
  A = lap2d(m); Af = full(A); N = m^2; b2 = ones(N,1); w = 2/(1+sin(pi/(m+1)));
  [~,a1] = iter(Af,b2,'J',1,tol); [~,a2] = iter(Af,b2,'GS',1,tol); [~,a3] = iter(Af,b2,'SOR',w,tol); [~,a4] = cg_simple(A,b2,tol); [~,a5] = pcg_ic(A,b2,ichol(A),tol);
  fprintf('m=%2d N=%4d : J %5d GS %5d SOR %4d CG %3d PCG %3d\n', m, N, numel(a1)-1, numel(a2)-1, numel(a3)-1, numel(a4)-1, numel(a5)-1);
end
% --- exercices
A3 = [4 -1 0; -1 4 -1; 0 -1 4]; b3 = [2;4;10]; x = zeros(3,1);
for k = 1:2, x = (b3 + [0 1 0;1 0 1;0 1 0]*x)./4; fprintf('Ex1 Jacobi k=%d : %s\n', k, mat2str(x',6)); end
x = zeros(3,1); for k = 1:2, for i = 1:3, x(i) = (b3(i) - A3(i,[1:i-1 i+1:3])*x([1:i-1 i+1:3]))/A3(i,i); end, fprintf('Ex1 GS k=%d : %s\n', k, mat2str(x',6)); end
fprintf('Ex1 solution exacte %s ; rho_J=%.4f\n', mat2str((A3\b3)',6), max(abs(eig(diag(diag(A3))\(diag(diag(A3))-A3)))));
A4 = [1 2;3 1]; fprintf('Ex2 Jacobi sur [1 2;3 1] : rho=%.4f ; apres permutation des lignes rho=%.4f\n', max(abs(eig(eye(2)-diag(diag(A4))\A4))), max(abs(eig(eye(2)-diag(diag(A4([2 1],:)))\A4([2 1],:)))));
fprintf('Ex3 w_opt n=100 : %.4f ; iterations SOR approx %.0f\n', 2/(1+sin(pi/101)), log(1e-8)/log(2/(1+sin(pi/101))-1));
% ===== complements : preconditionneurs sur le laplacien 2D 100 x 100
fprintf('--- complements ch03 ---\n');
m = 100; A = lap2d(m); n = m^2; b = ones(n,1); tol = 1e-8;
[~,~,~,it0] = pcg(A,b,tol,5000);
Dg = spdiags(diag(A),0,n,n); [~,~,~,it1] = pcg(A,b,tol,5000,Dg);
L0 = ichol(A); [~,~,~,it2] = pcg(A,b,tol,5000,L0,L0');
opts = struct('type','ict','droptol',1e-3); L1 = ichol(A,opts); [~,~,~,it3] = pcg(A,b,tol,5000,L1,L1');
fprintf('laplacien 2D %dx%d (n=%d, nnz(A)=%d) : sans precond. %d it ; diagonal %d it ; IC(0) %d it (nnz %d) ; IC seuil 1e-3 %d it (nnz %d)\n', m,m,n,nnz(A),it0,it1,it2,nnz(L0),it3,nnz(L1));
