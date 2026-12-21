% Chapitre 4 : systemes non lineaires
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
f = @(x) x.^3-2*x-5; df = @(x) 3*x.^2-2; xs = fzero(f,2,optimset('TolX',1e-15)); fprintf('racine de x^3-2x-5 : %.12f\n', xs);
% --- bissection
a = 2; b = 3; eb = []; for k = 1:45, c = (a+b)/2; if f(a)*f(c) <= 0, b = c; else, a = c; end, eb(end+1) = abs(c-xs); end %#ok<SAGROW>
fprintf('bissection : %d iterations pour |e|<1e-12 ; prevision log2(1/1e-12)=%.1f\n', find(eb<1e-12,1), log2(1/1e-12));
% --- point fixe g(x)=(2x+5)^(1/3), g'(x*)
g = @(x) (2*x+5).^(1/3); dg = @(x) (2/3)*(2*x+5).^(-2/3); x = 2; ef = abs(x-xs);
for k = 1:30, x = g(x); ef(end+1) = abs(x-xs); end
fprintf('point fixe : g''(x*)=%.4f, e_k+1/e_k = %.4f ; iterations pour 1e-12 : %d\n', dg(xs), ef(10)/ef(9), find(ef<1e-12,1)-1);
% --- Newton
x = 2; en = abs(x-xs); for k = 1:6, x = x - f(x)/df(x); en(end+1) = abs(x-xs); end
fprintf('Newton : erreurs %s\n', sprintf('%.2e ',en(1:5)));
fprintf('Newton : e_k+1/e_k^2 = %.4f (f''''/2f'' = %.4f)\n', en(4)/en(3)^2, 6*xs/(2*df(xs)));
% --- secante
x0 = 2; x1 = 3; es = [abs(x0-xs) abs(x1-xs)]; for k = 1:8, x2 = x1 - f(x1)*(x1-x0)/(f(x1)-f(x0)); x0 = x1; x1 = x2; es(end+1) = abs(x1-xs); if es(end)<1e-15, break, end, end %#ok<SAGROW>
fprintf('secante : erreurs %s\n', sprintf('%.2e ',es));
fprintf('secante : e(k+1)/(e(k)e(k-1)) = %.4f (f''''/2f''=%.4f) ; ordre theorique (1+sqrt5)/2=%.4f\n', es(7)/(es(6)*es(5)), 6*xs/(2*df(xs)), (1+sqrt(5))/2);
fig = figure; semilogy(0:numel(eb(1:40))-1,eb(1:40),'k-o',0:numel(ef)-1,ef,'b-s',0:numel(en)-1,max(en,1e-17),'r-d',0:numel(es)-1,max(es,1e-17),'m-^','MarkerSize',3.5,'LineWidth',1);
xlim([0 25]); ylim([1e-17 1]); xlabel('itération k'); ylabel('erreur |x_k - x*|'); grid on; legend('bissection','point fixe','Newton','sécante','Location','southwest');
sauver(fig,'ch04_ordres',6.2);
% --- echec de Newton : arctan
fa = @(x) atan(x); dfa = @(x) 1./(1+x.^2); x = 1.5; tr = x; for k = 1:6, x = x - fa(x)/dfa(x); tr(end+1) = x; end
fprintf('arctan Newton depuis 1.5 : %s\n', sprintf('%.3g ',tr));
% seuil : x0 tel que x1=-x0
xc = fzero(@(x) x-atan(x)*(1+x^2)+x, 1.4); fprintf('seuil de divergence arctan : x0 = %.6f\n', xc);
% Newton amorti (recherche lineaire)
x = 1.5; ka = 0; while abs(fa(x))>1e-12 && ka<60, d = -fa(x)/dfa(x); t = 1; while abs(fa(x+t*d)) >= abs(fa(x)) && t > 1e-8, t = t/2; end, x = x+t*d; ka = ka+1; end
fprintf('Newton amorti depuis 1.5 : |x|=%.1e en %d iterations\n', abs(x), ka);
% --- systeme de pompage : Newton 2D
R1 = 2; R2 = 8; Qt = 30; F = @(q) [q(1)+q(2)-Qt; R1*q(1)^2-R2*q(2)^2]; J = @(q) [1 1; 2*R1*q(1) -2*R2*q(2)];
q = [5;25]; fprintf('pompage : depart (5,25)\n'); for k = 1:6, q = q - J(q)\F(q); fprintf(' k=%d q=(%.6f, %.6f) ||F||=%.3e\n', k, q, norm(F(q))); end
warning('off','MATLAB:nearlySingularMatrix'); warning('off','MATLAB:singularMatrix');
for q0 = [15 15; 40 -10; 0 -10; 5 -3]'
  q = q0; for k = 1:40, q = q - J(q)\F(q); if norm(F(q))<1e-10, break, end, end; fprintf('depart (%g,%g) : (%.6f, %.6f) en %d it\n', q0, q, k);
end
% --- gradient contre Newton sur un systeme lineaire mal conditionne (G = 1/2||Ax-b||^2)
A = [1 0; 0 0.01]; b = [1;0.01]; xg = [0;0]; al = 1/norm(A)^2; kg = 0; while norm(A*xg-b) > 1e-8*norm(b) && kg < 1e6, xg = xg - al*A'*(A*xg-b); kg = kg+1; end
fprintf('gradient (cond=100) : %d iterations ; Newton : 1 iteration\n', kg);
% --- exercices
fprintf('Ex1 Newton sqrt(7) depuis 3 : %s\n', sprintf('%.10f ', (3+7/3)/2, ((3+7/3)/2+7/((3+7/3)/2))/2));
fprintf('Ex2 racine de cos x = x par point fixe : '); x = 1; for k=1:50, x = cos(x); end; fprintf('%.10f ; g''=%.4f\n', x, -sin(x));
G = @(v) [v(1)^2+v(2)^2-4; v(1)*v(2)-1]; JG = @(v) [2*v(1) 2*v(2); v(2) v(1)]; v = [2;0.5]; for k=1:8, v = v - JG(v)\G(v); end
fprintf('Ex3 cercle/hyperbole depuis (2,0.5) : (%.6f, %.6f)\n', v);
% ===== complements : bissection pas a pas, jacobienne approchee
fprintf('--- complements ch04 ---\n');
f = @(x) x.^3-2*x-5; a = 2; b = 3; fprintf('bissection : k, milieu, f(milieu)\n');
for k = 1:6, mid = (a+b)/2; fprintf('  %d  %.6f  %+.4f\n', k, mid, f(mid)); if f(a)*f(mid) <= 0, b = mid; else, a = mid; end, end
Qt = 30; R1 = 2; R2 = 8; Fp = @(q) [q(1)+q(2)-Qt; R1*q(1)^2-R2*q(2)^2]; Jan = @(q) [1 1; 2*R1*q(1) -2*R2*q(2)];
for hh = [1e-1 1e-4 1e-8 1e-12 1e-15]
  q = [5;25]; it = 0; while norm(Fp(q)) > 1e-10 && it < 50
    J = zeros(2); f0 = Fp(q); for j = 1:2, dq = zeros(2,1); dq(j) = hh*max(1,abs(q(j))); J(:,j) = (Fp(q+dq)-f0)/dq(j); end
    q = q - J\f0; it = it+1; end
  fprintf('jacobienne par differences finies h=%.0e : %d iterations, ||F|| final %.2e, q = (%.8f, %.8f)\n', hh, it, norm(Fp(q)), q(1), q(2));
end
q = [5;25]; it = 0; while norm(Fp(q)) > 1e-10 && it < 50, q = q - Jan(q)\Fp(q); it = it+1; end; fprintf('jacobienne analytique : %d iterations\n', it);
