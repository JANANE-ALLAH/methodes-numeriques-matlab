% Chapitre 8 : differences finies instationnaires (chaleur, ondes, advection)
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
nu = 1; N = 20; h = 1/N; x = (1:N-1)'*h; e = ones(N-1,1); Kh = spdiags([e -2*e e],-1:1,N-1,N-1)/h^2; I = speye(N-1);
lam = -4/h^2*sin(pi*h/2)^2;            % valeur propre discrete de sin(pi x)
% --- stabilite de FTCS : max|u| au cours du temps
rng(1); u0 = sin(pi*x) + 1e-6*randn(N-1,1);
fig = figure; col = {'b-','k--','r-'}; rr = [0.45 0.5 0.55];
for j = 1:3
  r = rr(j); dt = r*h^2/nu; nst = round(0.3/dt); u = u0; mx = zeros(1,nst+1); mx(1) = max(abs(u));
  for n = 1:nst, u = u + r*(Kh*u*h^2); mx(n+1) = max(abs(u)); end
  semilogy((0:nst)*dt,mx,col{j},'LineWidth',1.1); hold on;
  fprintf('FTCS r=%.2f : dt=%.5f, max|u| a t=0.3 : %.3e (solution exacte %.3e)\n', r, dt, mx(end), exp(-pi^2*0.3));
end
xlabel('temps t'); ylabel('max |u|'); grid on; legend('r = 0,45','r = 0,50','r = 0,55','Location','northwest'); ylim([1e-3 1e6]);
sauver(fig,'ch08_stabilite',5.8);
% --- facteur d'amplification
kh = pi; for r = [0.25 0.5 0.6], fprintf('G_FTCS(kh=pi, r=%.2f) = %.3f\n', r, 1-4*r*sin(kh/2)^2); end
fprintf('G_CN(kh=pi, r=10) = %.4f ; G_BTCS(kh=pi,r=10) = %.4f\n', (1-2*10)/(1+2*10), 1/(1+4*10));
% --- ordre en temps (vs solution semi-discrete exacte), T = 0.1
T = 0.1; uref = exp(lam*T)*sin(pi*x); dts = T./[20 40 80 160]; ee = zeros(3,numel(dts));
for j = 1:numel(dts)
  dt = dts(j); nst = round(T/dt); u1 = sin(pi*x); u2 = u1; u3 = u1;
  A2 = I - dt*Kh; A3 = I - dt/2*Kh; B3 = I + dt/2*Kh;
  for n = 1:nst, u1 = u1 + dt*(Kh*u1); u2 = A2\u2; u3 = A3\(B3*u3); end
  ee(:,j) = [norm(u1-uref,inf); norm(u2-uref,inf); norm(u3-uref,inf)];
end
nm = {'explicite','implicite','Crank-Nicolson'};
for i = 1:3, fprintf('%-15s erreurs %s ordres %s\n', nm{i}, sprintf('%.2e ',ee(i,:)), sprintf('%.2f ',log2(ee(i,1:end-1)./ee(i,2:end)))); end
fprintf('(r pour dt=T/20 : %.2f ; T/160 : %.3f)\n', T/20/h^2, T/160/h^2);
% erreur totale vs solution exacte de l'EDP, CN, N=20, dt=T/160
fprintf('erreur totale CN (vs EDP) : %.3e ; erreur spatiale pure %.3e\n', norm(u3-exp(-pi^2*T)*sin(pi*x),inf), abs(exp(lam*T)-exp(-pi^2*T)));
% --- equation des ondes : schema saute-mouton, c=1, impulsion gaussienne, T=2 (aller-retour)
N = 200; h = 1/N; xx = (0:N)'*h; u0 = exp(-200*(xx-0.5).^2); u0(1) = 0; u0(end) = 0; fig = figure; plot(xx,u0,'k-','LineWidth',1); hold on;
for nuc = [1.0 0.9 1.05]
  dt = nuc*h; nst = round(2/dt); up = u0; 
  uc = u0; uc(2:N) = u0(2:N) + 0.5*nuc^2*(u0(3:N+1)-2*u0(2:N)+u0(1:N-1));  % premier pas (vitesse nulle)
  mxx = 0;
  for n = 2:nst
    un = zeros(N+1,1); un(2:N) = 2*uc(2:N)-up(2:N)+nuc^2*(uc(3:N+1)-2*uc(2:N)+uc(1:N-1)); up = uc; uc = un; mxx = max(mxx,max(abs(uc)));
  end
  fprintf('ondes nu=%.2f : %d pas, erreur max au retour %.3e, max|u| %.3e\n', nuc, nst, max(abs(uc-u0)), mxx);
  if nuc == 0.9, plot(xx,uc,'r-','LineWidth',1); end
  if nuc == 1.0, plot(xx,uc,'b--','LineWidth',1); end
end
xlabel('x'); ylabel('u'); grid on; legend('t = 0 (et exact à t = 2)','CFL = 0,9','CFL = 1','Location','northeast'); xlim([0.2 0.8]);
sauver(fig,'ch08_ondes',5.8);
% --- advection : creneau, periodique, a=1, N=200, CFL 0.5, une periode
N = 200; h = 1/N; xx = (0:N-1)'*h; u0 = double(xx>0.25 & xx<0.5); nuc = 0.5; nst = round(1/(nuc*h));
up = u0; lw = u0; ft = u0;
for n = 1:nst
  up = up - nuc*(up - circshift(up,1));
  lw = lw - nuc/2*(circshift(lw,-1)-circshift(lw,1)) + nuc^2/2*(circshift(lw,-1)-2*lw+circshift(lw,1));
  if n <= 60, ft = ft - nuc/2*(circshift(ft,-1)-circshift(ft,1)); end
end
fprintf('advection CFL=0.5, une periode : amont max=%.3f min=%.3f ; Lax-Wendroff max=%.3f min=%.3f ; FTCS apres 60 pas max|u|=%.3e\n', max(up), min(up), max(lw), min(lw), max(abs(ft)));
fprintf('diffusion numerique amont D = a h (1-nu)/2 = %.5f ; largeur de front ~ sqrt(2 D t) = %.3f\n', h*(1-nuc)/2, sqrt(2*h*(1-nuc)/2));
fig = figure; plot(xx,u0,'k-',xx,up,'r-',xx,lw,'b--','LineWidth',1); grid on; xlabel('x'); ylabel('u'); legend('exacte','amont','Lax-Wendroff','Location','northeast'); ylim([-0.45 1.75]); xlim([0.1 0.65]);
sauver(fig,'ch08_advection',5.8);
% --- exercices
u = [0 0 1 0 0]'; r = 0.25; un = u; un(2:4) = u(2:4) + r*(u(3:5)-2*u(2:4)+u(1:3)); fprintf('Ex1 FTCS r=1/4 : %s\n', mat2str(un',4));
fprintf('Ex3 CFL air : dt <= h/c = %.3e s pour h = 1 cm\n', 0.01/340);
fprintf('Ex2 Pe cellule=%.1f\n', 1*0.05/0.01);
