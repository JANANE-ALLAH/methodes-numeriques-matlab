% Chapitre 5 : equations differentielles ordinaires
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% --- oscillateur amorti : m=1, k=4, c=0.4 ; x(0)=1, v(0)=0, T=5
k = 4; c = 0.4; w0 = 2; ze = c/(2*w0); wd = w0*sqrt(1-ze^2); T = 5;
xex = @(t) exp(-ze*w0*t).*(cos(wd*t)+ze*w0/wd*sin(wd*t));
fode = @(t,y) [y(2); -k*y(1)-c*y(2)]; Aosc = [0 1; -k -c];
Ns = [100 200 400 800 1600]; err = zeros(4,numel(Ns));
for j = 1:numel(Ns)
  N = Ns(j); h = T/N; y1 = [1;0]; y2 = y1; y3 = y1; y4 = y1; I2 = eye(2);
  for n = 1:N
    t = (n-1)*h;
    y1 = y1 + h*fode(t,y1);                                          % Euler explicite
    y2 = (I2-h*Aosc)\y2;                                             % Euler implicite
    a = fode(t,y3); b = fode(t+h,y3+h*a); y3 = y3 + h/2*(a+b);       % Heun (RK2)
    k1 = fode(t,y4); k2 = fode(t+h/2,y4+h/2*k1); k3 = fode(t+h/2,y4+h/2*k2); k4 = fode(t+h,y4+h*k3);
    y4 = y4 + h/6*(k1+2*k2+2*k3+k4);                                 % RK4
  end
  err(:,j) = abs([y1(1) y2(1) y3(1) y4(1)]' - xex(T));
end
nom = {'Euler explicite','Euler implicite','Heun (RK2)','RK4'};
for i = 1:4, fprintf('%-16s erreurs %s ordres %s\n', nom{i}, sprintf('%.2e ',err(i,:)), sprintf('%.2f ',log2(err(i,1:end-1)./err(i,2:end)))); end
h = T./Ns; fig = figure; loglog(h,err(1,:),'k-o',h,err(2,:),'b-s',h,err(3,:),'r-d',h,err(4,:),'m-^','MarkerSize',4,'LineWidth',1); hold on;
loglog(h,0.3*h,'k:',h,0.5*h.^2,'k:',h,0.3*h.^4,'k:'); grid on; xlabel('pas h'); ylabel('erreur sur x(T)'); legend(nom{:},'pentes 1, 2, 4','Location','southeast');
sauver(fig,'ch05_ordres',6.2);
% --- regions de stabilite absolue
[X,Y] = meshgrid(linspace(-4,2,500),linspace(-3.5,3.5,500)); Z = X+1i*Y;
fig = figure; contour(X,Y,abs(1+Z),[1 1],'k-','LineWidth',1.1); hold on; contour(X,Y,abs(1+Z+Z.^2/2),[1 1],'r--','LineWidth',1.1);
contour(X,Y,abs(1+Z+Z.^2/2+Z.^3/6+Z.^4/24),[1 1],'b-.','LineWidth',1.1); contour(X,Y,abs(1./(1-Z)),[1 1],'m:','LineWidth',1.3);
axis equal; grid on; xlabel('Re(h\lambda)'); ylabel('Im(h\lambda)'); legend('Euler explicite','RK2','RK4','Euler implicite (stable à l''extérieur)','Location','eastoutside');
sauver(fig,'ch05_stabilite',6.6,14);
zr = fzero(@(x) abs(1+x+x^2/2+x^3/6+x^4/24)-1,-2.5); fprintf('limite reelle RK4 : %.4f\n', zr);
% --- probleme raide y' = -lam (y - cos t), y(0)=0
lam = 1000; yex = @(t) (lam^2*cos(t)+lam*sin(t))/(lam^2+1) - lam^2/(lam^2+1)*exp(-lam*t);
fr = @(t,y) -lam*(y-cos(t)); T2 = 1;
for h = [0.0025 0.003 0.05]
  N = round(T2/h); ye = 0; yr = 0; yi = 0; me = 0; mr = 0;
  for n = 1:N
    t = (n-1)*h; ye = ye + h*fr(t,ye);
    k1 = fr(t,yr); k2 = fr(t+h/2,yr+h/2*k1); k3 = fr(t+h/2,yr+h/2*k2); k4 = fr(t+h,yr+h*k3); yr = yr + h/6*(k1+2*k2+2*k3+k4);
    yi = (yi + h*lam*cos(t+h))/(1+h*lam);
    me = max(me,abs(ye)); mr = max(mr,abs(yr));
  end
  fprintf('raide h=%.4f (lambda h=%.2f) : Euler expl. max|y|=%.3e ; RK4 max|y|=%.3e ; Euler impl. erreur finale %.3e (|y|<=1)\n', h, lam*h, me, mr, abs(yi-yex(N*h)));
end
% --- refroidissement d'une paroi de four (non lineaire)
rce = 1e5; hc = 10; ep = 0.8; sg = 5.670374e-8; Ta = 300; T0 = 1200;
fT = @(t,T) -(hc*(T-Ta)+ep*sg*(T^4-Ta^4))/rce;
[tr,Tr] = ode45(fT,[0 3600],T0,odeset('RelTol',1e-10,'AbsTol',1e-8)); tref = interp1(Tr,tr,600); fprintf('paroi : T(600 s)=%.3f K ; T(3600 s)=%.3f K ; temps pour 600 K = %.2f s (ode45 serre)\n', interp1(tr,Tr,600), Tr(end), tref);
for h = [60 20 5]
  N = round(3600/h); T = T0; for n = 1:N, k1 = fT(0,T); k2 = fT(0,T+h/2*k1); k3 = fT(0,T+h/2*k2); k4 = fT(0,T+h*k3); T = T + h/6*(k1+2*k2+2*k3+k4); end
  Te = T0; for n = 1:N, Te = Te + h*fT(0,Te); end
  Ti = T0; nit = 0; for n = 1:N, Tn = Ti; for it = 1:20, G = Tn - Ti - h*fT(0,Tn); dG = 1 + h*(hc+4*ep*sg*Tn^3)/rce; d = G/dG; Tn = Tn - d; nit = nit+1; if abs(d)<1e-10, break, end, end, Ti = Tn; end
  fprintf('  h=%3d s : RK4 %.4f K, Euler explicite %.4f K, Euler implicite %.4f K (%.1f it Newton/pas) ; reference %.4f K\n', h, T, Te, Ti, nit/N, Tr(end));
end
% --- exercices
fprintf('Ex1 Euler y''=-5y, h=0.5 : facteur %.2f ; h=0.4 : %.2f ; h=0.1 : %.2f\n', 1-5*0.5, 1-5*0.4, 1-5*0.1);
h = 0.1; fprintf('Ex2 Heun y''=-y h=0.1 : %.6f, exact %.6f, erreur %.2e ; RK4 : %.8f, erreur %.2e\n', 1-h+h^2/2, exp(-h), abs(1-h+h^2/2-exp(-h)), 1-h+h^2/2-h^3/6+h^4/24, abs(1-h+h^2/2-h^3/6+h^4/24-exp(-h)));
fprintf('Ex3 pas maximal RK4 pour lambda=-1000 : %.5f ; Euler explicite : %.4f\n', -zr/1000, 2/1000);
% ===== complements : pendule non lineaire, derive d'energie
fprintf('--- complements ch05 ---\n');
for th0d = [10 60 90 150 170]
  th0 = th0d*pi/180; Tex = 4*ellipke(sin(th0/2)^2);      % periode exacte / (2 pi) = 2K/pi pour omega0 = 1
  fprintf('pendule theta0=%3d deg : periode exacte = %.4f (x 2pi/omega0 : %.4f) ; ecart a la linearisation 2pi : %+.2f %%\n', th0d, Tex, Tex/(2*pi), 100*(Tex/(2*pi)-1));
end
% RK4 sur le pendule a 90 deg : periode mesuree
f = @(t,y) [y(2); -sin(y(1))]; th0 = pi/2; Tex = 4*ellipke(0.5); h = 0.01; y = [th0;0]; t = 0; yold = y; tc = NaN;
while t < 2*Tex, k1 = f(t,y); k2 = f(t,y+h/2*k1); k3 = f(t,y+h/2*k2); k4 = f(t,y+h*k3); ynew = y+h/6*(k1+2*k2+2*k3+k4); tn = t+h;
  if y(1) > 0 && ynew(1) <= 0 && isnan(tc), tc = t + h*y(1)/(y(1)-ynew(1)); end, y = ynew; t = tn; end
fprintf('pendule 90 deg RK4 h=0.01 : premier passage par zero a t=%.5f ; quart de periode exact %.5f\n', tc, Tex/4);
% energie : oscillateur x''+x=0 sur 100 periodes, h = 0.1
Np = 100; T = 2*pi*Np; h = 0.1; nst = round(T/h); E0 = 0.5;
ye = [1;0]; yr = [1;0]; xv = 1; vv = 0; for k = 1:nst
  ye = ye + h*[ye(2); -ye(1)];
  k1 = [yr(2);-yr(1)]; k2 = [yr(2)+h/2*k1(2); -(yr(1)+h/2*k1(1))]; k3 = [yr(2)+h/2*k2(2); -(yr(1)+h/2*k2(1))]; k4 = [yr(2)+h*k3(2); -(yr(1)+h*k3(1))]; yr = yr + h/6*(k1+2*k2+2*k3+k4);
  vv = vv - h/2*xv; xv = xv + h*vv; vv = vv - h/2*xv;                      % Stormer-Verlet
end
fprintf('energie apres 100 periodes (h=0.1, E0=0.5) : Euler explicite %.4g ; RK4 %.6f ; Verlet %.6f\n', 0.5*(ye'*ye), 0.5*(yr'*yr), 0.5*(vv^2+xv^2));
