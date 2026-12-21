function c = cd1d(N,u,D,sch)
% Volumes finis 1D, convection-diffusion u c' = D c'', c(0)=1, c(1)=0, N mailles.
% sch : 'C' centre, 'U' amont, 'H' hybride (centre si Pe_h<=2, sinon amont).
h = 1/N; Ph = u*h/D; upw = ~(sch == 'C' || (sch == 'H' && Ph <= 2));
if ~upw, Fa = u/2 + D/h; Fb = u/2 - D/h; else, Fa = u + D/h; Fb = -D/h; end
e = ones(N,1);
A = spdiags([[-Fa*e(2:N);0] (Fa-Fb)*e [0;Fb*e(2:N)]],-1:1,N,N); b = zeros(N,1);
A(1,1) = Fa + 2*D/h; b(1) = u + 2*D/h;                 % face ouest : flux u c_b - 2D/h (c_1 - c_b), c_b = 1
if ~upw, A(N,N) = 2*D/h - Fb; else, A(N,N) = u + 2*D/h - Fb; end   % face est : c_b = 0
c = A\b;
end
