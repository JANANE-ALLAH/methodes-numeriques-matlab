% Chapitre 10 : elements finis 1D
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
fl = @(x) pi^2*sin(pi*x); ue = @(x) sin(pi*x); due = @(x) pi*cos(pi*x);
Ns = [4 8 16 32 64]; R = zeros(2,3,numel(Ns));
for p = 1:2, for j = 1:numel(Ns), [~,~,a,b,c] = fem1d_bar(Ns(j),p,fl,ue,due); R(p,:,j) = [a b c]; end, end
for p = 1:2
  L2 = squeeze(R(p,1,:))'; H1 = squeeze(R(p,2,:))'; mx = squeeze(R(p,3,:))';
  fprintf('P%d : erreur L2 %s ordres %s\n', p, sprintf('%.3e ',L2), sprintf('%.2f ',log2(L2(1:end-1)./L2(2:end))));
  fprintf('    erreur H1 %s ordres %s\n', sprintf('%.3e ',H1), sprintf('%.2f ',log2(H1(1:end-1)./H1(2:end))));
  fprintf('    erreur nodale max %s\n', sprintf('%.2e ',mx));
end
% --- ex : barre -u''=1, 2 elements P1
fprintf('Ex1 barre u(0)=0, u''(1)=0, f=1, 2 elements P1 : u(0.5), u(1) = ');
h = 0.5; K = [2 -1 0;-1 2 -1;0 -1 1]/h; F = [h; h; h/2]; uu = K(2:3,2:3)\F(2:3); fprintf('%.6f %.6f (exact 0.375 0.5)\n', uu);
% --- poutre console de Hermite : EI=1, L=1
EI = 1; Lb = 1; Ke = EI/Lb^3*[12 6*Lb -12 6*Lb; 6*Lb 4*Lb^2 -6*Lb 2*Lb^2; -12 -6*Lb 12 -6*Lb; 6*Lb 2*Lb^2 -6*Lb 4*Lb^2];
Kr = Ke(3:4,3:4); Pf = 1; w = Kr\[Pf;0]; fprintf('poutre console, charge en bout, 1 element : fleche %.8f ; exacte PL^3/3EI = %.8f ; rotation %.6f (PL^2/2EI=%.6f)\n', w(1), 1/3, w(2), 0.5);
q = 1; Fq = q*[Lb/2; Lb^2/12; Lb/2; -Lb^2/12]; w = Kr\Fq(3:4); fprintf('console, charge repartie, 1 element : fleche %.8f ; exacte qL^4/8EI=%.8f\n', w(1), 1/8);
% poutre sur appuis simples, 2 elements, charge repartie : fleche a mi-portee
h = 0.5; k1 = EI/h^3*[12 6*h -12 6*h; 6*h 4*h^2 -6*h 2*h^2; -12 -6*h 12 -6*h; 6*h 2*h^2 -6*h 4*h^2]; Kg = zeros(6); Kg(1:4,1:4) = k1; Kg(3:6,3:6) = Kg(3:6,3:6)+k1;
f1 = q*[h/2; h^2/12; h/2; -h^2/12]; Fg = zeros(6,1); Fg(1:4) = f1; Fg(3:6) = Fg(3:6)+f1; fr = [2 3 4 6]; ug = Kg(fr,fr)\Fg(fr);
fprintf('appuis simples, 2 elements : w(L/2) = %.8f ; exact 5qL^4/384EI = %.8f ; (DF N=20 : 0.01304688)\n', ug(2), 5/384);
% --- ailette (Medium, partie 1, sans rayonnement) : -kA T'' + hP (T-Ta) = 0, T(0)=T0, T'(L)=0
k = 25; d = 0.010; Lf = 0.12; hc = 20; Ta = 293; T0 = 600; A = pi*d^2/4; P = pi*d; m2 = hc*P/(k*A); m = sqrt(m2);
Tex = @(x) Ta + (T0-Ta)*cosh(m*(Lf-x))/cosh(m*Lf); q0ex = k*A*m*(T0-Ta)*tanh(m*Lf);
fprintf('ailette : mL = %.4f ; T(L) exacte = %.4f K ; flux a la base %.5f W\n', m*Lf, Tex(Lf), q0ex);
for Nn = [10 20 40 80]
  h = Lf/Nn; x = (0:Nn)'*h;
  % FE P1
  K = sparse(Nn+1,Nn+1); F = zeros(Nn+1,1);
  for e = 1:Nn, dof = [e e+1]; K(dof,dof) = K(dof,dof) + k*A/h*[1 -1;-1 1] + hc*P*h/6*[2 1;1 2]; F(dof) = F(dof) + hc*P*Ta*h/2*[1;1]; end
  T = zeros(Nn+1,1); T(1) = T0; T(2:end) = K(2:end,2:end)\(F(2:end)-K(2:end,1)*T0); q1 = K(1,:)*T - F(1);
  % DF : noeud fictif en bout
  e1 = ones(Nn,1); M = spdiags([-e1 (2+m2*h^2)*e1 -e1],-1:1,Nn,Nn); M(Nn,Nn-1) = -2; rhs = m2*h^2*Ta*e1; rhs(1) = rhs(1)+T0;
  Td = [T0; M\rhs]; qd = -k*A*(-3*Td(1)+4*Td(2)-Td(3))/(2*h);
  fprintf('N=%2d : FE P1 max err %.3e, T(L) err %.3e, flux err %.3e | DF max err %.3e, T(L) err %.3e, flux err %.3e\n', Nn, max(abs(T-Tex(x))), abs(T(end)-Tex(Lf)), abs(q1-q0ex), max(abs(Td-Tex(x))), abs(Td(end)-Tex(Lf)), abs(qd-q0ex));
end
Nn = 10; h = Lf/Nn; x = (0:Nn)'*h; K = sparse(Nn+1,Nn+1); F = zeros(Nn+1,1);
for e = 1:Nn, dof = [e e+1]; K(dof,dof) = K(dof,dof) + k*A/h*[1 -1;-1 1] + hc*P*h/6*[2 1;1 2]; F(dof) = F(dof) + hc*P*Ta*h/2*[1;1]; end
T = zeros(Nn+1,1); T(1) = T0; T(2:end) = K(2:end,2:end)\(F(2:end)-K(2:end,1)*T0);
fig = figure; tiledlayout(1,2,'Padding','compact','TileSpacing','compact'); nexttile;
hh = [0.25 0.125 0.0625 0.03125 1/64]; loglog(hh,squeeze(R(1,1,:)),'k-o',hh,squeeze(R(1,2,:)),'b-s',hh,squeeze(R(2,1,:)),'r-d',hh,squeeze(R(2,2,:)),'m-^','MarkerSize',3.5); hold on;
loglog(hh,3*hh.^2,'k:',hh,0.3*hh.^3,'k:'); grid on; xlabel('pas h'); ylabel('erreur'); legend('P1, L^2','P1, H^1','P2, L^2','P2, H^1','Location','southeast','FontSize',7);
nexttile; xf = linspace(0,Lf,200); plot(xf*100,Tex(xf),'k-',x*100,T,'ro','MarkerSize',3.5); grid on; xlabel('x (cm)'); ylabel('T (K)'); legend('exacte','EF P1, 10 éléments','Location','northeast','FontSize',7);
sauver(fig,'ch10_fem1d',5.6,13);
% --- exercices
fprintf('Ex2 raideur P1 EA/h, h=0.5, EA=1 : %s\n', mat2str([1 -1;-1 1]/0.5));
fprintf('Ex3 console L=2 m, P=1 kN, EI=2e4 kN m2 : fleche %.6f m\n', 1*2^3/(3*2e4));
% ===== complements : treillis plan et poutre continue
fprintf('--- complements ch10 ---\n');
E = 210e9; Ab = 1e-3; xy = [0 0; 4 0; 2 2]; el = [1 2; 1 3; 2 3]; K = zeros(6); Lb = zeros(3,1);
for e = 1:3
  i = el(e,1); j = el(e,2); d = xy(j,:)-xy(i,:); L = norm(d); c = d(1)/L; s = d(2)/L; Lb(e) = L; Tt = [c s]; dof = [2*i-1 2*i 2*j-1 2*j];
  Ke = E*Ab/L*[c*c c*s -c*c -c*s; c*s s*s -c*s -s*s; -c*c -c*s c*c c*s; -c*s -s*s c*s s*s]; K(dof,dof) = K(dof,dof) + Ke;
end
Fl = zeros(6,1); Fl(6) = -20e3; fr = [3 5 6]; u = zeros(6,1); u(fr) = K(fr,fr)\Fl(fr);       % noeud 1 bloque (ux,uy), noeud 2 : uy bloque
R = K*u - Fl; N = zeros(3,1); for e = 1:3, i = el(e,1); j = el(e,2); d = xy(j,:)-xy(i,:); c = d(1)/Lb(e); s = d(2)/Lb(e); N(e) = E*Ab/Lb(e)*[-c -s c s]*u([2*el(e,1)-1 2*el(e,1) 2*el(e,2)-1 2*el(e,2)]); end
fprintf('treillis : u3 = (%.4e, %.4e) m ; efforts normaux (kN) %s ; reactions (kN) %s\n', u(5), u(6), mat2str(N'/1e3,5), mat2str(R([1 2 4])'/1e3,5));
fprintf('  verification : N12 = %.4f kN, N13 = N23 = %.4f kN ; v3 = sum(N n L)/EA = %.4e m\n', 10, -20/(2*sin(pi/4)), -(2*(-14142.1356)*(-0.70710678)*sqrt(8)+10000*0.5*4)/(E*Ab));
% poutre continue a deux travees egales (Hermite, un element par travee), EI = 1, L = 1, q = 1
EI = 1; L = 1; q = 1; ke = EI/L^3*[12 6*L -12 6*L; 6*L 4*L^2 -6*L 2*L^2; -12 -6*L 12 -6*L; 6*L 2*L^2 -6*L 4*L^2]; fe = q*[L/2; L^2/12; L/2; -L^2/12];
Kg = zeros(6); Fg = zeros(6,1); Kg(1:4,1:4) = ke; Kg(3:6,3:6) = Kg(3:6,3:6)+ke; Fg(1:4) = fe; Fg(3:6) = Fg(3:6)+fe; lib = [2 4 6]; ug = zeros(6,1); ug(lib) = Kg(lib,lib)\Fg(lib);
Rg = Kg*ug - Fg; fprintf('poutre continue : rotations (A,B,C) = %s (qL^3/48 = %.6f) ; reactions (A,B,C) = %s (3/8, 5/4, 3/8)\n', mat2str(ug(lib)',6), 1/48, mat2str(Rg([1 3 5])',6));
fe1 = ke*ug(1:4) - fe; fprintf('  moment a l''appui central (effort nodal de la travee 1) : %.6f (qL^2/8 = %.6f)\n', fe1(4), 1/8);
