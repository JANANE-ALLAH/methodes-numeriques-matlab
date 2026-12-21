% Chapitre 13 : projets de bureau d'etudes
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
sg = 5.670374e-8;
% ===== A. ailette avec rayonnement (differences finies + Newton)
k = 25; d = 0.010; L = 0.12; hc = 20; Ta = 293; T0 = 600; A = pi*d^2/4; P = pi*d; N = 40; dx = L/N; x = (0:N)'*dx; res = zeros(1,2); Tt = res; qq = res;
for ie = 1:2
  ep = [0 0.7]; eps_ = ep(ie);
  Fv = @(T) ailF(T,T0,Ta,k,A,P,hc,eps_,sg,dx); Jv = @(T) ailJ(T,Ta,k,A,P,hc,eps_,sg,dx);
  [T,it,hist] = newton_sys(Fv,Jv,T0*ones(N,1)); Tf = [T0;T]; q0 = -k*A*(-3*Tf(1)+4*Tf(2)-Tf(3))/(2*dx); res(ie) = it; Tt(ie) = Tf(end); qq(ie) = q0;
  fprintf('ailette eps=%.1f : %d iterations Newton ; T(L)=%.2f K ; q0=%.4f W ; historique %s\n', eps_, it, Tf(end), q0, sprintf('%.1e ',hist));
  if ie == 1, Tf0 = Tf; else, Tf1 = Tf; end
end
fprintf('ailette : le rayonnement augmente le flux de %.1f %% et refroidit l extremite de %.1f K\n', 100*(qq(2)/qq(1)-1), Tt(1)-Tt(2));
% linearisation figee du rayonnement a Tref
for Tref = [350 450 550]
  hr = 4*0.7*sg*Tref^3; m2 = (hc+hr)*P/(k*A); q0l = k*A*sqrt(m2)*(T0-Ta)*tanh(sqrt(m2)*L); fprintf('  rayonnement lineaire fige a %d K : h_r=%.2f W/m2K, q0=%.4f W (erreur %+.1f %%)\n', Tref, hr, q0l, 100*(q0l/qq(2)-1));
end
fig = figure; plot(x*100,Tf0,'k-',x*100,Tf1,'r--','LineWidth',1.1); grid on; xlabel('x (cm)'); ylabel('T (K)'); legend('convection seule','convection + rayonnement (\epsilon = 0,7)','Location','northeast'); sauver(fig,'ch13_ailette',5.4);
% ===== B. mur de four a conductivite variable (volumes finis + Newton)
e = 0.20; k0 = 0.30; Tref = 300; T1 = 1100; Ta = 295; hc = 12; ep = 0.9; N = 40; dx = e/N; xw = (0:N)'*dx; betas = [0 4e-4 8e-4 1.6e-3]; Tw = zeros(N+1,numel(betas)); qloss = zeros(size(betas)); itw = qloss;
for ib = 1:numel(betas)
  be = betas(ib); Fw = @(T) murF(T,T1,Ta,k0,Tref,be,hc,ep,sg,dx);
  Jw = @(T) fdjac(Fw,T);
  [T,it] = newton_sys(Fw,Jw,T1*ones(N,1)); Tw(:,ib) = [T1;T]; itw(ib) = it; qloss(ib) = hc*(T(end)-Ta)+ep*sg*(T(end)^4-Ta^4);
  fprintf('mur beta=%.1e : %d iterations ; T face froide %.2f K ; perte %.2f W/m2\n', be, it, T(end), qloss(ib));
end
fprintf('mur : perte relative a beta=0 : %s ; hausse T face froide : %s K\n', sprintf('%+.1f %% ', 100*(qloss./qloss(1)-1)), sprintf('%.1f ', Tw(end,:)-Tw(end,1)));
be = 8e-4; Phi = k0*(Tw(:,3)-Tref) + k0*be*(Tw(:,3)-Tref).^2/2; fprintf('Kirchhoff : plus grande derivee seconde de Phi sur le mur : %.2e (Phi ~ %.0f)\n', max(abs(diff(Phi,2))), max(Phi));
fig = figure; plot(xw*100,Tw(:,1),'k-',xw*100,Tw(:,2),'b--',xw*100,Tw(:,3),'r-.',xw*100,Tw(:,4),'m:','LineWidth',1.1); grid on; xlabel('x (cm)'); ylabel('T (K)'); legend('\beta = 0','4\cdot10^{-4}','8\cdot10^{-4}','1,6\cdot10^{-3} K^{-1}','Location','northeast'); sauver(fig,'ch13_mur',5.4);
% ===== C. plaque de refroidissement de batterie (elements finis P1 + Newton)
a = 0.40; ee = 0.003; kk = 237; Q0 = 500; cc = 2.5; alphas = [0 0.01 0.02 0.04 0.05 0.10 0.15 0.20 0.30];
for n = [10 20 40 80 160]
  [p,t] = mesh_tri(a,a,n,n); [K,~,Ar] = fem2d_p1(p,t,kk*ee,@(x,y) 0*x); mm = accumarray(t(:),repmat(Ar/3,3,1),[size(p,1) 1]);
  fx = find(p(:,1)<1e-12|p(:,1)>a-1e-12|p(:,2)<1e-12|p(:,2)>a-1e-12); lib_ = setdiff(1:size(p,1),fx); th = zeros(size(p,1),1); alpha = 0.02;
  [th,itp] = battery(K,mm,lib_,th,alpha,Q0,cc);
  ic = find(abs(p(:,1)-a/2)<1e-9 & abs(p(:,2)-a/2)<1e-9); fprintf('plaque n=%3d : centre %.4f K (%d it)\n', n, th(ic), itp);
end
n = 40; [p,t] = mesh_tri(a,a,n,n); [K,~,Ar] = fem2d_p1(p,t,kk*ee,@(x,y) 0*x); mm = accumarray(t(:),repmat(Ar/3,3,1),[size(p,1) 1]);
fx = find(p(:,1)<1e-12|p(:,1)>a-1e-12|p(:,2)<1e-12|p(:,2)>a-1e-12); lib_ = setdiff(1:size(p,1),fx); th = zeros(size(p,1),1); pk = zeros(size(alphas)); qb = pk; itn = pk;
for ia = 1:numel(alphas)
  al = alphas(ia); if ia > 1, for as = linspace(alphas(ia-1),al,max(2,ceil((al-alphas(ia-1))/0.005)+1)), [th,itp] = battery(K,mm,lib_,th,as,Q0,cc); end, else, [th,itp] = battery(K,mm,lib_,th,al,Q0,cc); end, pk(ia) = max(th); itn(ia) = itp;
  qb(ia) = sum(mm.*(Q0*(1+al*th) - 2*cc*abs(th).^0.25.*th));
  fprintf('alpha=%.2f : pic %.3f K, chaleur evacuee %.2f W, %d iterations\n', al, pk(ia), qb(ia), itp);
end
th0 = zeros(size(p,1),1); [thA,~] = battery(K,mm,lib_,th0,0.02,Q0,cc);
fr = setdiff(1:size(p,1),setdiff(fx,find(p(:,2)>a-1e-9 & p(:,1)>1e-9 & p(:,1)<a-1e-9))); [thI,itI] = battery(K,mm,fr,th0,0.02,Q0,cc); fprintf('bord haut isole (condition naturelle) : pic %.3f K (%d it) contre %.3f K\n', max(thI), itI, max(thA));
fig = figure; semilogy(alphas,pk,'k-o','MarkerSize',4,'LineWidth',1.1); hold on; plot([0 0.3],[60 60],'r--'); grid on; xlabel('\alpha (1/K)'); ylabel('élévation maximale \theta_{max} (K)'); text(0.02,90,'seuil d''élévation admissible : 60 K','Color','r','FontSize',8); sauver(fig,'ch13_batterie',5.4);
% --- exercices
fprintf('Ex1 ailette tout convection : m = %.4f 1/m, mL = %.4f ; q0 = %.4f W\n', sqrt(20*pi*0.01/(25*pi*0.01^2/4)), sqrt(20*pi*0.01/(25*pi*0.01^2/4))*0.12, 25*(pi*0.01^2/4)*sqrt(20*pi*0.01/(25*pi*0.01^2/4))*(600-293)*tanh(sqrt(20*pi*0.01/(25*pi*0.01^2/4))*0.12));
fprintf('Ex2 mur a conductivite constante : q = k (T1-T2)/e ; Phi lineaire ; k moyenne pour beta=1.6e-3 entre 1100 et %.1f K : %.4f W/mK\n', Tw(end,4), k0*(1+1.6e-3*((1100+Tw(end,4))/2-Tref)));
function F = ailF(T,T0,Ta,k,A,P,hc,ep,sg,dx)
Tg = [T0; T; T(end-1)]; loss = hc*P*(T-Ta) + ep*sg*P*(T.^4-Ta^4); F = Tg(1:end-2) - 2*Tg(2:end-1) + Tg(3:end) - dx^2/(k*A)*loss;
end
function J = ailJ(T,Ta,k,A,P,hc,ep,sg,dx)
N = numel(T); dl = -dx^2/(k*A)*(hc*P+4*ep*sg*P*T.^3); J = spdiags([[ones(N-2,1);2;0] (-2+dl) [0;ones(N-1,1)]],-1:1,N,N);
end
function F = murF(T,T1,Ta,k0,Tref,be,hc,ep,sg,dx)
Tf = [T1;T]; Tm = (Tf(2:end)+Tf(1:end-1))/2; fl = k0*(1+be*(Tm-Tref)).*(Tf(2:end)-Tf(1:end-1))/dx; F = zeros(size(T));
F(1:end-1) = fl(2:end) - fl(1:end-1); F(end) = -fl(end) - (hc*(T(end)-Ta)+ep*sg*(T(end)^4-Ta^4));
end
function J = fdjac(F,T)
n = numel(T); f0 = F(T); J = sparse(n,n);
for j = 1:n, h = 1e-6*max(1,abs(T(j))); Tp = T; Tp(j) = Tp(j)+h; col = (F(Tp)-f0)/h; ii = max(1,j-1):min(n,j+1); J(ii,j) = col(ii); end
end
function [th,it] = battery(K,mm,fr,th,alpha,Q0,cc)
Rf = @(u) K(fr,fr)*u + mm(fr).*(2*cc*abs(u).^0.25.*u - Q0*(1+alpha*u));
Jf = @(u) K(fr,fr) + spdiags(mm(fr).*(2.5*cc*abs(u).^0.25 - alpha*Q0),0,numel(fr),numel(fr));
[u,it] = newton_sys(Rf,Jf,th(fr),1e-10,80,true); th(fr) = u;
end
