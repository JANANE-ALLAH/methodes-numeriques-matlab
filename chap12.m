% Chapitre 12 : comparer les trois methodes ; du spatial au temporel
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% --- meme probleme, trois methodes : -lap u = 2 pi^2 sin(pi x) sin(pi y) sur le carre unite, u=0 au bord
Ns = [8 16 32 64]; err = zeros(3,numel(Ns)); fm = @(x,y) 2*pi^2*sin(pi*x).*sin(pi*y); um = @(x,y) sin(pi*x).*sin(pi*y);
for j = 1:numel(Ns)
  N = Ns(j); h = 1/N; m = N-1; [X,Y] = ndgrid((1:m)*h); u = lap2d(m)\(h^2*fm(X(:),Y(:))); err(1,j) = max(abs(u-um(X(:),Y(:))));     % DF
  [p,t] = mesh_tri(1,1,N,N); [K,F] = fem2d_p1(p,t,1,fm); n = size(p,1); bd = find(p(:,1)<1e-12|p(:,1)>1-1e-12|p(:,2)<1e-12|p(:,2)>1-1e-12); in = setdiff(1:n,bd);
  uf = zeros(n,1); uf(in) = K(in,in)\F(in); err(2,j) = max(abs(uf-um(p(:,1),p(:,2))));                                                   % EF
  m = N; [Xc,Yc] = ndgrid(((1:m)-0.5)*h); T1 = spdiags([-ones(m,1) 2*ones(m,1) -ones(m,1)],-1:1,m,m); T1(1,1) = 3; T1(m,m) = 3;
  Av = kron(speye(m),T1) + kron(T1,speye(m)); uv = Av\(h^2*fm(Xc(:),Yc(:))); err(3,j) = max(abs(uv-um(Xc(:),Yc(:))));                       % VF
  if N == 32, nnzs = [nnz(lap2d(N-1)) nnz(K) nnz(Av)]; ddl = [(N-1)^2 n N^2]; end
end
nm = {'DF 5 points','EF P1','VF centres'};
for i = 1:3, fprintf('%-11s erreurs %s ordres %s\n', nm{i}, sprintf('%.3e ',err(i,:)), sprintf('%.2f ',log2(err(i,1:end-1)./err(i,2:end)))); end
fprintf('N=32 : nnz DF %d, EF %d, VF %d ; inconnues DF %d, EF %d (dont %d imposees), VF %d\n', nnzs, ddl(1), ddl(2), ddl(2)-ddl(1), ddl(3));
% --- plaque chauffee sans source : moyenne des quatre volumes autour d'un noeud = solution DF (identite exacte)
a = 0.30; Tb = 300; Ts = 20; N = 16; m = N-1; A5 = lap2d(m); bb = zeros(m); bb(:,1) = Tb; bb(1,:) = bb(1,:)+Ts; bb(m,:) = bb(m,:)+Ts; bb(:,m) = bb(:,m)+Ts; Ud = reshape(A5\bb(:),m,m);
m = N; T1 = spdiags([-ones(m,1) 2*ones(m,1) -ones(m,1)],-1:1,m,m); T1(1,1) = 3; T1(m,m) = 3; Av = kron(speye(m),T1) + kron(T1,speye(m));
bv = zeros(m); bv(:,1) = 2*Tb; bv(1,:) = bv(1,:)+2*Ts; bv(m,:) = bv(m,:)+2*Ts; bv(:,m) = bv(:,m)+2*Ts; Uv = reshape(Av\bv(:),m,m);
Vm = (Uv(1:m-1,1:m-1)+Uv(2:m,1:m-1)+Uv(1:m-1,2:m)+Uv(2:m,2:m))/4; fprintf('plaque N=16 : max |moyenne des 4 volumes - DF| = %.2e (sur %d noeuds)\n', max(max(abs(Vm(1:m-1,2:m-1)-Ud(1:m-1,2:m-1)))), (m-1)*(m-2));
% --- valeurs propres : barre fixe-fixe, c=1, L=1, N=20
N = 20; h = 1/N; e1 = ones(N-1,1); K = spdiags([-e1 2*e1 -e1],-1:1,N-1,N-1)/h; Mc = spdiags([e1 4*e1 e1],-1:1,N-1,N-1)*h/6; Ml = speye(N-1)*h;
wc = sqrt(sort(eig(full(K),full(Mc)))); wl = sqrt(sort(eig(full(K),full(Ml)))); ne = (1:N-1)'*pi;
Mm = (Mc+Ml)/2; wm = sqrt(sort(eig(full(K),full(Mm))));
for n = [1 5 10 19], fprintf('mode %2d : exact %.4f ; consistante %.4f (%+.2f %%) ; concentree %.4f (%+.2f %%) ; moyenne %.4f (%+.3f %%)\n', n, ne(n), wc(n), 100*(wc(n)/ne(n)-1), wl(n), 100*(wl(n)/ne(n)-1), wm(n), 100*(wm(n)/ne(n)-1)); end
fprintf('formules : consistante n=1 : %.5f ; concentree n=1 : %.5f\n', sqrt(6/h^2*(1-cos(pi*h))/(2+cos(pi*h))), 2/h*sin(pi*h/2));
fig = figure; s = (1:N-1)'/N; plot(s,wc./ne,'r-o',s,wl./ne,'b-s',s,wm./ne,'k-^','MarkerSize',3.5,'LineWidth',1); hold on; plot([0 1],[1 1],'k:'); grid on; xlabel('n / N'); ylabel('\omega_h / \omega_{exacte}'); legend('masse consistante','masse concentrée (= DF)','moyenne','Location','southwest');
sauver(fig,'ch12_frequences',6);
% --- pas de temps critique : valeurs propres maximales
lc = max(eig(full(Mc\K))); ll = max(eig(full(Ml\K))); fprintf('omega_max : consistante %.4f (sqrt(12)/h=%.4f) ; concentree %.4f (2/h=%.4f)\n', sqrt(lc), sqrt(12)/h, sqrt(ll), 2/h);
fprintf('pas critique 2/omega_max : consistante %.5f (h/sqrt3=%.5f) ; concentree %.5f (h=%.5f)\n', 2/sqrt(lc), h/sqrt(3), 2/sqrt(ll), h);
% chaleur : u_t = u_xx, differences centrales en temps (Euler explicite) avec M u' = -K u : stabilite dt <= 2/lambda_max
lamC = max(eig(full(Mc\K))); lamL = max(eig(full(Ml\K))); fprintf('chaleur : dt critique consistante %.4e (h^2/6=%.4e) ; concentree %.4e (h^2/2=%.4e)\n', 2/lamC, h^2/6, 2/lamL, h^2/2);
rng(2); u0 = sin(pi*(1:N-1)'*h) + 1e-8*randn(N-1,1); dt = 0.4*h^2/1; nst = round(0.2/dt); uc = u0; ul = u0;
for k = 1:nst, uc = uc - dt*(Mc\(K*uc)); ul = ul - dt*(Ml\(K*ul)); end
fprintf('chaleur, dt = 0.4 h^2 apres t=0.2 : concentree max|u| = %.4f (exact %.4f) ; consistante max|u| = %.3e\n', max(abs(ul)), exp(-pi^2*0.2), max(abs(uc)));
% --- Newmark (beta=1/4, gamma=1/2), mode 1 de la barre fixe-fixe, masse consistante
ui = sin(pi*(1:N-1)'*h); dts = [0.1 0.05 0.025]; wh = wc(1);
for dt = dts
  nst = round(2/dt); u = ui; v = 0*u; acc = -(Mc\(K*u)); trace = zeros(1,nst+1); trace(1) = u(N/2);
  Mef = Mc + 0.25*dt^2*K;
  for k = 1:nst
    rhs = -K*(u + dt*v + 0.25*dt^2*acc); an = Mef\rhs; un = u + dt*v + dt^2*(0.25*acc+0.25*an); vn = v + dt*0.5*(acc+an); u = un; v = vn; acc = an; trace(k+1) = u(N/2);
  end
  wN = 2/dt*atan(wh*dt/2); iq = round(0.5/dt)+1; wsim = acos(trace(iq)/trace(1))/0.5; fprintf('Newmark dt=%.3f : omega simule %.5f ; theorie %.5f ; omega_h = %.5f ; exact pi = %.5f ; periode %+.3f %% (EF seul %+.3f %%)\n', dt, wsim, wN, wh, pi, 100*(pi/wN-1), 100*(pi/wh-1));
end
fprintf('Newmark stable meme pour dt = 5 h : '); dt = 5*h; nst = round(4/dt); u = ui; v = 0*u; acc = -(Mc\(K*u)); Mef = Mc + 0.25*dt^2*K; mx = 0;
for k = 1:nst, rhs = -K*(u + dt*v + 0.25*dt^2*acc); an = Mef\rhs; un = u + dt*v + dt^2*(0.25*acc+0.25*an); vn = v + dt*0.5*(acc+an); u = un; v = vn; acc = an; mx = max(mx,max(abs(u))); end
fprintf('max|u| = %.4f (borne 1)\n', mx);
% --- exercices
fprintf('Ex1 un element, fixe-libre, EA=rho A=L=1 : omega^2 consistante = %.4f -> %.4f (exact pi/2 = %.4f) ; concentree = %.4f -> %.4f\n', 3, sqrt(3), pi/2, 2, sqrt(2));
