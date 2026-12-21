% Chapitre 2 : systemes lineaires, methodes directes
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% --- reseau d'amortisseurs (TP1)
c0=2; c1=3; c2=1; c3=4; C=[c0+c1 -c1 0; -c1 c1+c2 -c2; 0 -c2 c2+c3]; F=[1;4;7];
v = gauss(C,F,true); fprintf('reseau : v = (%.6f, %.6f, %.6f) ; residu %.2e ; det C = %.4f\n', v, norm(C*v-F), det(C));
% --- pivot : A = [1e-20 1; 1 1]
A = [1e-20 1; 1 1]; b = [1; 2];
fprintf('sans pivot x = (%.4f, %.4f) ; avec pivot x = (%.4f, %.4f) ; exact (1,1) a 1e-20 pres\n', gauss(A,b,false), gauss(A,b,true));
% --- cout : flops mesures et 2n^3/3
for n = [50 100 200]
  A = rand(n)+n*eye(n); [~,fl] = gauss(A,rand(n,1),true);
  fprintf('n=%3d flops=%.4e  2n^3/3=%.4e  rapport %.4f\n', n, fl, 2*n^3/3, fl/(2*n^3/3));
end
% --- LU et plusieurs seconds membres ; Cholesky
[L,U,P] = lu(C); fprintf('LU : ||PC-LU|| = %.2e ; L(2,1)=%.4f L(3,2)=%.4f\n', norm(P*C-L*U), L(2,1), L(3,2));
R = chol(C); fprintf('Cholesky : ||C-R''R|| = %.2e ; diag R = (%.4f %.4f %.4f)\n', norm(C-R'*R), diag(R));
% --- Thomas contre gauss : erreur et flops
n = 10000; e = ones(n,1); d = rand(n,1); x1 = thomas(-e(2:end),2*e,-e(2:end),d);
Kt = spdiags([-e 2*e -e],-1:1,n,n); x2 = Kt\d; fprintf('Thomas n=%d : ecart avec backslash creux %.2e ; 8n=%d operations contre 2n^3/3=%.2e\n', n, norm(x1-x2,inf), 8*n, 2*n^3/3);
% --- parois de four (n=4) : 80 60 40 20
n=4; K = 2*eye(n)-diag(ones(n-1,1),1)-diag(ones(n-1,1),-1); T = gauss(K,[100;0;0;0],true)'; fprintf('paroi n=4 : T = %s\n', mat2str(T,6));
% --- remplissage (fill-in) du Laplacien 2D, m=30
m = 30; A = lap2d(m); n = m^2; p = symrcm(A); q = amd(A); fprintf('m=%d n=%d nnz(A)=%d bande=%d\n', m, n, nnz(A), m);
[Lc,~] = chol(A,'lower'); fprintf('Cholesky ordre naturel : nnz(L)=%d ; RCM : %d ; AMD : %d ; dense n(n+1)/2=%d\n', nnz(Lc), nnz(chol(A(p,p),'lower')), nnz(chol(A(q,q),'lower')), n*(n+1)/2);
fprintf('stockage dense n=%d : %.1f Mo ; creux : %.2f Mo\n', n, n^2*8/1e6, nnz(A)*12/1e6);
for m = [100 200], n=m^2; fprintf('m=%d n=%d : dense %.2f Go ; creux %.2f Mo\n', m, n, n^2*8/1e9, nnz(lap2d(m))*12/1e6); end
fig = figure; tiledlayout(1,3,'Padding','compact','TileSpacing','compact'); m=15; A=lap2d(m);
nexttile; spy(A); title('A, ordre naturel'); xlabel('');
nexttile; Lc=chol(A,'lower'); spy(Lc+Lc'); title(sprintf('L : %d non nuls',nnz(Lc)));  xlabel('');
q=amd(A); nexttile; Lq=chol(A(q,q),'lower'); spy(Lq+Lq'); title(sprintf('L, AMD : %d',nnz(Lq))); xlabel('');
sauver(fig,'ch02_remplissage',4.6,12.5);
% --- exercices
A=[2 1 1;4 3 3;8 7 9]; L=eye(3); U=A; for k=1:2, for i=k+1:3, L(i,k)=U(i,k)/U(k,k); U(i,:)=U(i,:)-L(i,k)*U(k,:); end, end
fprintf('Ex1 LU sans pivot : L=%s U=%s det=%g\n', mat2str(L), mat2str(U), prod(diag(U)));
fprintf('Ex2 det = %.4f ; cond_inf(C)=%.4f\n', det(C), cond(C,inf));
fprintf('Ex3 x pour reseau avec F=[0;0;1] : %s\n', mat2str((C\[0;0;1])',6));
% ===== complements : elimination detaillee du banc d'essai, residu contre erreur
fprintf('--- complements ch02 ---\n');
C = [5 -3 0;-3 4 -1;0 -1 5]; F = [1;4;7]; A1 = [C F]; fprintf('matrice augmentee\n'); disp(A1);
m21 = A1(2,1)/A1(1,1); A1(2,:) = A1(2,:) - m21*A1(1,:); fprintf('multiplicateur m21 = %.4f ; apres L2 <- L2 - m21 L1\n', m21); disp(A1);
m32 = A1(3,2)/A1(2,2); A1(3,:) = A1(3,:) - m32*A1(2,:); fprintf('multiplicateur m32 = %.6f ; apres L3 <- L3 - m32 L2\n', m32); disp(A1);
x3 = A1(3,4)/A1(3,3); x2 = (A1(2,4)-A1(2,3)*x3)/A1(2,2); x1 = (A1(1,4)-A1(1,2)*x2)/A1(1,1); fprintf('remontee : x3 = %.4f, x2 = %.4f, x1 = %.4f\n', x3, x2, x1);
for n = [6 8 10 12]
  H = hilb(n); xe = ones(n,1); bb = H*xe; xs = H\bb; r = bb - H*xs;
  fprintf('Hilbert n=%2d : cond = %.2e ; residu relatif %.2e ; erreur relative %.2e\n', n, cond(H), norm(r)/norm(bb), norm(xs-xe)/norm(xe));
end
