function [eL2,eH1] = err2d_p1(p,t,u,ue,gue)
% Erreurs L2 et H1 (semi-norme) d'une solution P1 ; regle des milieux d'aretes (degre 2).
x = p(:,1); y = p(:,2); x1 = x(t(:,1)); x2 = x(t(:,2)); x3 = x(t(:,3)); y1 = y(t(:,1)); y2 = y(t(:,2)); y3 = y(t(:,3));
u1 = u(t(:,1)); u2 = u(t(:,2)); u3 = u(t(:,3)); A = (x1.*(y2-y3)+x2.*(y3-y1)+x3.*(y1-y2))/2;
b = [y2-y3 y3-y1 y1-y2]; c = [x3-x2 x1-x3 x2-x1]; gx = (b(:,1).*u1+b(:,2).*u2+b(:,3).*u3)./(2*A); gy = (c(:,1).*u1+c(:,2).*u2+c(:,3).*u3)./(2*A);
mx = {(x1+x2)/2,(x2+x3)/2,(x3+x1)/2}; my = {(y1+y2)/2,(y2+y3)/2,(y3+y1)/2}; uh = {(u1+u2)/2,(u2+u3)/2,(u3+u1)/2};
eL2 = 0; eH1 = 0;
for j = 1:3
  eL2 = eL2 + sum(A/3.*(uh{j}-ue(mx{j},my{j})).^2);
  [ex,ey] = gue(mx{j},my{j}); eH1 = eH1 + sum(A/3.*((gx-ex).^2+(gy-ey).^2));
end
eL2 = sqrt(eL2); eH1 = sqrt(eH1);
end
