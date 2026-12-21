% Chapitre 9 : volumes finis
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% --- mur composite : k=1 sur [0,0.3], k=10 sur [0.3,1], T(0)=100, T(1)=20
L = 1; Li = 0.3; k1 = 1; k2 = 10; Tl = 100; Tr = 20; qex = (Tl-Tr)/(Li/k1+(L-Li)/k2); Tint = Tl - qex*Li/k1;
fprintf('exact : q=%.4f W/m2, T interface=%.4f\n', qex, Tint);
kf = @(x) k1*(x<=Li+1e-12) + k2*(x>Li+1e-12);
for N = [10 11 20 21 40 41 80 81]
  h = L/N; xc = ((1:N)'-0.5)*h; kc = kf(xc);
  Kf = [2*kc(1)/h; 2*kc(1:N-1).*kc(2:N)./((kc(1:N-1)+kc(2:N))*h); 2*kc(N)/h];      % conductances de face (harmonique)
  A = spdiags([[-Kf(2:N);0] Kf(1:N)+Kf(2:N+1) [0;-Kf(2:N)]],-1:1,N,N);
  b = zeros(N,1); b(1) = Kf(1)*Tl; b(N) = Kf(N+1)*Tr; T = A\b; qV = Kf(1)*(Tl-T(1));
  xn = (0:N)'*h; kn = kf(xn); Kn = (kn(1:N)+kn(2:N+1))/(2*h);                     % DF : moyenne arithmetique
  B = spdiags([[-Kn(2:N-1);0] Kn(1:N-1)+Kn(2:N) [0;-Kn(2:N-1)]],-1:1,N-1,N-1); bb = zeros(N-1,1); bb(1) = Kn(1)*Tl; bb(N-1) = Kn(N)*Tr; Td = B\bb; qD = Kn(1)*(Tl-Td(1));
  if abs(Li/h-round(Li/h)) < 1e-9, pos = 'face'; else, pos = 'maille'; end
  fprintf('N=%3d (interface sur une %s) : FV q=%.4f (err %.2e) | DF q=%.4f (err %.2e)\n', N, pos, qV, abs(qV-qex)/qex, qD, abs(qD-qex)/qex);
end
fprintf('moyennes pour k=1 et 10 : harmonique %.4f, arithmetique %.4f\n', 2*1*10/11, 5.5);
% --- convection-diffusion : u c' = D c'', c(0)=1, c(1)=0, u=1, D=0.01 (Pe=100)
u = 1; D = 0.01; Pe = u/D; cex = @(x) (exp(Pe)-exp(Pe*x))/(exp(Pe)-1); nom = 'CUH';
for N = [20 50 100 200]
  h = 1/N; xc = ((1:N)'-0.5)*h; r = zeros(1,3); mn = zeros(1,3);
  for s = 1:3, c = cd1d(N,u,D,nom(s)); r(s) = max(abs(c-cex(xc))); mn(s) = min(c); if s == 1, mx1 = max(c); end, end
  fprintf('N=%3d Pe_h=%5.2f : erreur max C %.3e U %.3e H %.3e ; min(c) C %.3e U %.3e ; max(c) C %.3f\n', N, u*h/D, r, mn(1), mn(2), mx1);
end
N = 20; h = 1/N; xc = ((1:N)'-0.5)*h; xf = linspace(0,1,400); fig = figure; plot(xf,cex(xf),'k-','LineWidth',1); hold on;
plot(xc,cd1d(N,u,D,'C'),'r-o','MarkerSize',3.5); plot(xc,cd1d(N,u,D,'U'),'b-s','MarkerSize',3.5); xlabel('x'); ylabel('c'); grid on;
legend('exacte','centré','amont','Location','southwest'); sauver(fig,'ch09_convdiff',5.8);
% --- plaque 2D : -div(grad u) = 2 pi^2 sin(pi x) sin(pi y), u=0 au bord ; volumes centres, Dirichlet sur les faces
ms = [8 16 32 64 128]; e2 = zeros(size(ms)); cons = zeros(size(ms));
for j = 1:numel(ms)
  m = ms(j); h = 1/m; xc = ((1:m)-0.5)*h; [X,Y] = ndgrid(xc); ue = sin(pi*X).*sin(pi*Y); s = 2*pi^2*ue;
  T1 = spdiags([-ones(m,1) 2*ones(m,1) -ones(m,1)],-1:1,m,m); T1(1,1) = 3; T1(m,m) = 3;
  A = (kron(speye(m),T1) + kron(T1,speye(m))); u = A\(h^2*s(:));              % (flux sortant sur chaque maille) h^2 s
  e2(j) = max(abs(u-ue(:)));
  % bilan global : somme des sources = somme des flux de bord (2 u_bord / h * h)
  U = reshape(u,m,m); fb = 2*sum(U(1,:)) + 2*sum(U(m,:)) + 2*sum(U(:,1)) + 2*sum(U(:,m)); cons(j) = abs(fb - sum(s(:))*h^2)/(sum(s(:))*h^2);
end
fprintf('2D erreurs %s ordres %s\n', sprintf('%.3e ',e2), sprintf('%.3f ',log2(e2(1:end-1)./e2(2:end))));
fprintf('2D defaut de bilan global (relatif) %s\n', sprintf('%.1e ',cons));
fprintf('integrale exacte de la source = %.6f ; somme des mailles m=8 : %.6f\n', 8, 8*(1+0*1));
m = 8; h = 1/m; xc = ((1:m)-0.5)*h; [X,Y] = ndgrid(xc); fprintf('  somme des sources (m=8) = %.6f ; (m=64) = %.6f\n', sum(sum(2*pi^2*sin(pi*X).*sin(pi*Y)))*h^2, sum(sum(2*pi^2*sin(pi*(((1:64)-0.5)/64)'*ones(1,64)).*sin(pi*ones(64,1)*(((1:64)-0.5)/64))))/64^2);
% --- exercices
fprintf('Ex1 R=%.4f m2K/W ; q=%.4f W/m2\n', Li/k1+(L-Li)/k2, qex);
fprintf('Ex2 Pe_h(u=2,h=0.01,D=0.001)=%.1f ; Ex3 hybride : central tant que Pe_h<=2 -> h<=%.4f pour u=1, D=0.01\n', 2*0.01/0.001, 2*0.01/1);
