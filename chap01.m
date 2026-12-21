% Chapitre 1 : erreurs, normes, conditionnement
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% --- epsilon machine par une boucle
e = 1; while 1+e/2 > 1, e = e/2; end
fprintf('epsilon machine (boucle) = %.4e ; eps = %.4e\n', e, eps);
fprintf('0.1+0.2-0.3 = %.4e ; erreur relative = %.4e\n', 0.1+0.2-0.3, abs(0.1+0.2-0.3)/0.3);
% --- annulation : (1-cos x)/x^2 -> 1/2
x = [1e-1 1e-4 1e-6 1e-8 1e-9];
naif = (1-cos(x))./x.^2; stable = 2*sin(x/2).^2./x.^2;
for i = 1:numel(x), fprintf('x=%.0e  naif=%.10f  stable=%.10f\n', x(i), naif(i), stable(i)); end
% --- derivee par differences finies : troncature + arrondi
h = logspace(-16,0,300); f = @sin; x0 = 1; ex = cos(x0);
eav = abs((f(x0+h)-f(x0))./h - ex);
ece = abs((f(x0+h)-f(x0-h))./(2*h) - ex);
[m1,i1] = min(eav); [m2,i2] = min(ece);
fprintf('avant : erreur min %.2e en h=%.1e (sqrt(eps)=%.1e)\n', m1, h(i1), sqrt(eps));
fprintf('centre: erreur min %.2e en h=%.1e (eps^(1/3)=%.1e)\n', m2, h(i2), eps^(1/3));
fprintf('a h=1e-8 : avant %.2e, centre %.2e ; a h=1e-5 : avant %.2e, centre %.2e\n', ...
  abs((f(x0+1e-8)-f(x0))/1e-8-ex), abs((f(x0+1e-8)-f(x0-1e-8))/2e-8-ex), ...
  abs((f(x0+1e-5)-f(x0))/1e-5-ex), abs((f(x0+1e-5)-f(x0-1e-5))/2e-5-ex));
fig = figure; loglog(h,eav,'k-',h,ece,'b--','LineWidth',1.1); hold on;
loglog(h(h>1e-6),h(h>1e-6)*0.4,'k:',h(h>1e-4),h(h>1e-4).^2*0.15,'k:'); loglog(h(h<1e-9),1e-16./h(h<1e-9),'k:');
xlabel('pas h'); ylabel('erreur sur la dérivée'); grid on; ylim([1e-12 1]);
legend('différence avant','différence centrée','pentes 1, 2 et -1','Location','south');
sauver(fig,'ch01_derivee',6.2);
% --- conditionnement : Hilbert
warning('off','MATLAB:nearlySingularMatrix');
for n = [4 8 12]
  H = hilb(n); xs = ones(n,1); b = H*xs; xh = H\b;
  fprintf('Hilbert n=%2d cond=%.3e erreur relative=%.3e (cond*eps=%.1e)\n', n, cond(H), norm(xh-xs)/norm(xs), cond(H)*eps);
end
% --- treillis a deux barres : cond de [1 cos t; 0 sin t]
for t = [90 10 1 0.1]
  th = t*pi/180; K = [1 cos(th); 0 sin(th)]; fprintf('theta=%5.1f deg cond=%.3e\n', t, cond(K));
end
% --- matrice de raideur 1D : cond ~ N^2
for N = [10 100 1000]
  K = spdiags([-ones(N,1) 2*ones(N,1) -ones(N,1)],-1:1,N,N); fprintf('N=%4d cond(K)=%.4e ; 4(N+1)^2/pi^2=%.4e\n', N, cond(full(K)), 4*(N+1)^2/pi^2);
end
% --- exercices
A = [1 1; 1 1.0001]; fprintf('Ex2 cond2([1 1;1 1.0001])=%.4e ; cond_inf=%.4e\n', cond(A), cond(A,inf));
fprintf('Ex3 log10 cond(hilb(8)) = %.2f ; erreur relative observee = %.2e\n', log10(cond(hilb(8))), norm(hilb(8)\(hilb(8)*ones(8,1))-1)/sqrt(8));
fprintf('Ex1 relatif 0.1+0.2 : %.3e ; n u = 1e6 u somme de 0.1 : erreur %.3e\n', abs(0.1+0.2-0.3)/0.3, abs(sum(0.1*ones(1e6,1))-1e5));
% ===== complements : formules mal ecrites, sommation, depassement, variance
fprintf('--- complements ch01 ---\n');
b = 1e8; c = 1; rac = sqrt(b^2-4*c); xg = (b+rac)/2; xp_naif = (b-rac)/2; xp_bon = c/xg;      % x^2 - b x + 1 = 0
fprintf('x^2 - 1e8 x + 1 : grande racine %.10e ; petite racine naive %.6e ; stable (c/xg) %.10e ; erreur relative naive %.2e\n', xg, xp_naif, xp_bon, abs(xp_naif-xp_bon)/xp_bon);
n = 1e6; s_av = single(0); for k = 1:n, s_av = s_av + single(1)/single(k); end
s_ar = single(0); for k = n:-1:1, s_ar = s_ar + single(1)/single(k); end
s_ex = sum(1./(n:-1:1)');
fprintf('serie harmonique 1e6 termes en simple precision : sens croissant %.6f ; decroissant %.6f ; reference double %.6f ; erreurs relatives %.2e et %.2e\n', s_av, s_ar, s_ex, abs(double(s_av)-s_ex)/s_ex, abs(double(s_ar)-s_ex)/s_ex);
fprintf('simple : eps = %.3e, realmax = %.3e ; double : eps = %.3e, realmin = %.3e, realmax = %.3e\n', eps('single'), realmax('single'), eps, realmin, realmax);
x = 1e200; y = 1e200; fprintf('sqrt(x^2+y^2) pour x=y=1e200 : %g ; hypot : %.6e\n', sqrt(x^2+y^2), hypot(x,y));
fprintf('exp(710) = %g ; exp(-746) = %g ; 0/0 = %g ; 1/0 = %g\n', exp(710), exp(-746), 0/0, 1/0);
rng(5); d = 1e8 + [1 2 3 4 5 6 7 8 9 10]'*0.1; m = mean(d); v_naif = (mean(d.^2)-m^2)*numel(d)/(numel(d)-1); v_bon = sum((d-m).^2)/(numel(d)-1);
fprintf('variance de 1e8+(0,1..1) : formule E[x^2]-E[x]^2 = %.6g ; formule en deux passes = %.6g ; exacte %.6g\n', v_naif, v_bon, var(0.1*(1:10)));
