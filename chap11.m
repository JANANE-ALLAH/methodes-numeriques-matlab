% Chapitre 11 : elements finis 2D
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% --- solution manufacturee sur le carre unite
ue = @(x,y) sin(pi*x).*sin(pi*y); gue = @(x,y) deal(pi*cos(pi*x).*sin(pi*y), pi*sin(pi*x).*cos(pi*y)); f = @(x,y) 2*pi^2*sin(pi*x).*sin(pi*y);
Ns = [4 8 16 32 64]; E2 = zeros(3,numel(Ns));
for j = 1:numel(Ns)
  N = Ns(j); [p,t] = mesh_tri(1,1,N,N); [K,F] = fem2d_p1(p,t,1,f); bd = find(p(:,1)<1e-12|p(:,1)>1-1e-12|p(:,2)<1e-12|p(:,2)>1-1e-12); in = setdiff(1:size(p,1),bd);
  u = zeros(size(p,1),1); u(in) = K(in,in)\F(in); [eL,eH] = err2d_p1(p,t,u,ue,gue); E2(:,j) = [eL; eH; max(abs(u-ue(p(:,1),p(:,2))))];
end
nm = {'L2','H1','nodale max'};
for i = 1:3, fprintf('manufacturee %-10s %s ordres %s\n', nm{i}, sprintf('%.3e ',E2(i,:)), sprintf('%.2f ',log2(E2(i,1:end-1)./E2(i,2:end)))); end
[p,t] = mesh_tri(1,1,16,16); fprintf('maillage 16x16 : %d noeuds, %d triangles ; nnz(K)=%d\n', size(p,1), size(t,1), nnz(fem2d_p1(p,t,1,f)));
% --- plaque chauffee : carre 0.30 m, k=45, bas a 300 C, autres cotes a 20 C ; centre exact 90 C
a = 0.30; Tb = 300; Ts = 20; Nc = [4 8 16 32 64]; Tc = zeros(size(Nc)); Tcen = Tc; qb = Tc; nn_ = 1:2:399; Tex = Ts + (Tb-Ts)*sum(4./(nn_*pi).*sin(nn_*pi/2).*exp(-nn_*pi*0.25).*(1-exp(-2*nn_*pi*0.75))./(1-exp(-2*nn_*pi))); fprintf('plaque : T(a/2,a/4) exacte (serie) = %.6f ; centre exact par symetrie 90\n', Tex); TcD = Tc; diffFD = Tc;
for j = 1:numel(Nc)
  N = Nc(j); [p,t] = mesh_tri(a,a,N,N); [K,F] = fem2d_p1(p,t,45,@(x,y) 0*x); n = size(p,1); Tv = Ts*ones(n,1); Tv(p(:,2)<1e-12) = Tb; fx = find(p(:,1)<1e-12|p(:,1)>a-1e-12|p(:,2)<1e-12|p(:,2)>a-1e-12); in = setdiff(1:n,fx);
  T = Tv; T(in) = K(in,in)\(F(in)-K(in,fx)*Tv(fx)); ic = find(abs(p(:,1)-a/2)<1e-9 & abs(p(:,2)-a/4)<1e-9); Tc(j) = T(ic); Tcen(j) = T(find(abs(p(:,1)-a/2)<1e-9 & abs(p(:,2)-a/2)<1e-9)); R0 = K*T-F; qb(j) = -sum(R0(p(:,2)<1e-12));
  % meme probleme par differences finies a 5 points
  m = N-1; Tg = Ts*ones(N+1); Tg(:,1) = Tb; A5 = lap2d(m); bb = zeros(m); bb(:,1) = Tb; bb(1,:) = bb(1,:)+Ts; bb(m,:) = bb(m,:)+Ts; bb(:,m) = bb(:,m)+Ts; ud = A5\bb(:); Ud = reshape(ud,m,m);
  TcD(j) = Ud(N/2,N/4); Tfe = reshape(T,N+1,N+1); diffFD(j) = max(max(abs(Tfe(2:N,2:N)-Ud)));
end
fprintf('plaque : T(a/2,a/4) EF %s ; erreur %s ; ordres %s\n', sprintf('%.5f ',Tc), sprintf('%.2e ',abs(Tc-Tex)), sprintf('%.2f ',log2(abs(Tc(1:end-1)-Tex)./abs(Tc(2:end)-Tex))));
fprintf('plaque : T(a/2,a/4) DF %s ; ecart max EF-DF %s ; centre EF %s\n', sprintf('%.5f ',TcD), sprintf('%.1e ',diffFD), sprintf('%.5f ',Tcen));
fprintf('plaque : flux face basse (reaction) selon N : %s W/m\n', sprintf('%.1f ',qb));
N = 32; [p,t] = mesh_tri(a,a,N,N); [K,F] = fem2d_p1(p,t,45,@(x,y) 0*x); n = size(p,1); Tv = Ts*ones(n,1); Tv(p(:,2)<1e-12) = Tb; fx = find(p(:,1)<1e-12|p(:,1)>a-1e-12|p(:,2)<1e-12|p(:,2)>a-1e-12); in = setdiff(1:n,fx);
T = Tv; T(in) = K(in,in)\(F(in)-K(in,fx)*Tv(fx));
% flux de chaleur par la reaction nodale sur le bord bas (W par metre d'epaisseur)
R = K*T - F; qbas = -sum(R(p(:,2)<1e-12)); fprintf('flux total evacue par la face basse (reaction) : %.2f W/m ; bilan de tous les bords : %.2e\n', -qbas, sum(R));
fig = figure; Tm = reshape(T,N+1,N+1); contourf(reshape(p(:,1),N+1,N+1)*100,reshape(p(:,2),N+1,N+1)*100,Tm,[20 40 60 80 100 130 170 220 300],'LineColor','k'); colormap(flipud(gray(10))); colorbar; axis equal tight; xlabel('x (cm)'); ylabel('y (cm)');
sauver(fig,'ch11_plaque',6.2,9.5);
% --- elasticite plane : console L=10, H=1, E=1e3, nu=0.3, P=1
Lc = 10; Hc = 1; Eel = 1000; nu = 0.3; P = 1; I = Hc^3/12; dEB = P*Lc^3/(3*Eel*I);
[dref,ndref] = elas_cantilever(200,20,'q4',Lc,Hc,Eel,nu,P); fprintf('console : Euler-Bernoulli %.5f ; reference Q4 200x20 (%d ddl) %.5f\n', dEB, ndref, dref);
mailles = [10 1; 20 2; 40 4; 80 8]; tab = zeros(size(mailles,1),2);
for j = 1:size(mailles,1)
  for s = 1:2, ty = {'cst','q4'}; tab(j,s) = elas_cantilever(mailles(j,1),mailles(j,2),ty{s},Lc,Hc,Eel,nu,P); end
  fprintf('maillage %2dx%d : CST %.5f (%.3f) | Q4 %.5f (%.3f)   [rapport a la reference]\n', mailles(j,:), tab(j,1), tab(j,1)/dref, tab(j,2), tab(j,2)/dref);
end
% --- exercices
[p,t] = mesh_tri(1,1,1,1); [K,~] = fem2d_p1(p,t,1,@(x,y) 0*x); fprintf('Ex1 K d''un carre coupe en 2 triangles (k=1) :\n%s\n', mat2str(full(K),4));
fprintf('Ex2 aire triangle (0,0),(2,0),(0,1) : %.2f ; gradients b=[%s]\n', 1, mat2str([0-1 1-0 0-0]));
% ===== complements : gradient (flux, contrainte) par element et lissage nodal
fprintf('--- complements ch11 ---\n');
ue = @(x,y) sin(pi*x).*sin(pi*y); gx_ex = @(x,y) pi*cos(pi*x).*sin(pi*y); gy_ex = @(x,y) pi*sin(pi*x).*cos(pi*y); f = @(x,y) 2*pi^2*sin(pi*x).*sin(pi*y);
Nn = [8 16 32 64]; er = zeros(2,numel(Nn));
for j = 1:numel(Nn)
  N = Nn(j); [p,t] = mesh_tri(1,1,N,N); [K,F] = fem2d_p1(p,t,1,f); bd = find(p(:,1)<1e-12|p(:,1)>1-1e-12|p(:,2)<1e-12|p(:,2)>1-1e-12); in = setdiff(1:size(p,1),bd);
  u = zeros(size(p,1),1); u(in) = K(in,in)\F(in);
  x = p(:,1); y = p(:,2); x1 = x(t(:,1)); x2 = x(t(:,2)); x3 = x(t(:,3)); y1 = y(t(:,1)); y2 = y(t(:,2)); y3 = y(t(:,3)); Ar = (x1.*(y2-y3)+x2.*(y3-y1)+x3.*(y1-y2))/2;
  b_ = [y2-y3 y3-y1 y1-y2]; c_ = [x3-x2 x1-x3 x2-x1]; gx = sum(b_.*u(t),2)./(2*Ar); gy = sum(c_.*u(t),2)./(2*Ar);
  xc = (x1+x2+x3)/3; yc = (y1+y2+y3)/3; er(1,j) = max(max(abs(gx-gx_ex(xc,yc))),max(abs(gy-gy_ex(xc,yc))));
  wsum = accumarray(t(:),repmat(Ar,3,1),[size(p,1) 1]); gxn = accumarray(t(:),repmat(Ar.*gx,3,1),[size(p,1) 1])./wsum; gyn = accumarray(t(:),repmat(Ar.*gy,3,1),[size(p,1) 1])./wsum;
  er(2,j) = max(max(abs(gxn(in)-gx_ex(x(in),y(in)))),max(abs(gyn(in)-gy_ex(x(in),y(in)))));
end
fprintf('gradient : erreur max par element (centroide) %s ordres %s\n', sprintf('%.3e ',er(1,:)), sprintf('%.2f ',log2(er(1,1:end-1)./er(1,2:end))));
fprintf('gradient : erreur max apres lissage nodal (noeuds interieurs) %s ordres %s\n', sprintf('%.3e ',er(2,:)), sprintf('%.2f ',log2(er(2,1:end-1)./er(2,2:end))));
