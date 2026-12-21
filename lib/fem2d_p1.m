function [K,F,A] = fem2d_p1(p,t,kc,f)
% Elements finis P1 pour -div(k grad u) = f : matrice K, second membre F, aires A.
% kc : conductivite par element (scalaire ou vecteur) ; f : f(x,y).
nt = size(t,1); n = size(p,1); x = p(:,1); y = p(:,2);
x1 = x(t(:,1)); x2 = x(t(:,2)); x3 = x(t(:,3)); y1 = y(t(:,1)); y2 = y(t(:,2)); y3 = y(t(:,3));
b = [y2-y3 y3-y1 y1-y2]; c = [x3-x2 x1-x3 x2-x1]; A = (x1.*(y2-y3)+x2.*(y3-y1)+x3.*(y1-y2))/2;
II = zeros(nt,9); JJ = II; VV = II; q = 0;
for i = 1:3, for j = 1:3
  q = q+1; II(:,q) = t(:,i); JJ(:,q) = t(:,j); VV(:,q) = kc.*(b(:,i).*b(:,j)+c(:,i).*c(:,j))./(4*A);
end, end
K = sparse(II(:),JJ(:),VV(:),n,n);
f12 = f((x1+x2)/2,(y1+y2)/2); f23 = f((x2+x3)/2,(y2+y3)/2); f31 = f((x3+x1)/2,(y3+y1)/2);
F = accumarray(t(:),[A/6.*(f12+f31); A/6.*(f12+f23); A/6.*(f23+f31)],[n 1]);
end
