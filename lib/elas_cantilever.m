function [dtip,nd] = elas_cantilever(nx,ny,type,Lc,Hc,E,nu,P)
% Console en contraintes planes (epaisseur 1), encastree en x=0, effort P vers le bas sur l'extremite.
% type : 'cst' (triangles) ou 'q4' (quadrangles, Gauss 2x2). Retourne la fleche moyenne de l'extremite.
x = linspace(0,Lc,nx+1); y = linspace(0,Hc,ny+1); [X,Y] = ndgrid(x,y); p = [X(:) Y(:)]; nn = size(p,1);
id = @(i,j) i + (nx+1)*(j-1); [I,J] = ndgrid(1:nx,1:ny); q = [id(I(:),J(:)) id(I(:)+1,J(:)) id(I(:)+1,J(:)+1) id(I(:),J(:)+1)];
D = E/(1-nu^2)*[1 nu 0; nu 1 0; 0 0 (1-nu)/2]; K = sparse(2*nn,2*nn);
if strcmp(type,'cst'), el = [q(:,[1 2 3]); q(:,[1 3 4])]; else, el = q; end
for e = 1:size(el,1)
  ne = size(el,2); xy = p(el(e,:),:); dof = reshape([2*el(e,:)-1; 2*el(e,:)],1,[]);
  if ne == 3
    b = [xy(2,2)-xy(3,2) xy(3,2)-xy(1,2) xy(1,2)-xy(2,2)]; c = [xy(3,1)-xy(2,1) xy(1,1)-xy(3,1) xy(2,1)-xy(1,1)]; A = det([ones(3,1) xy])/2;
    B = zeros(3,6); B(1,1:2:5) = b; B(2,2:2:6) = c; B(3,1:2:5) = c; B(3,2:2:6) = b; B = B/(2*A); Ke = A*(B'*D*B);
  else
    Ke = zeros(8); g = 1/sqrt(3);
    for s = [-g g], for r = [-g g]
      dN = 0.25*[-(1-s) (1-s) (1+s) -(1+s); -(1-r) -(1+r) (1+r) (1-r)]; Jm = dN*xy; dX = Jm\dN;
      B = zeros(3,8); B(1,1:2:7) = dX(1,:); B(2,2:2:8) = dX(2,:); B(3,1:2:7) = dX(2,:); B(3,2:2:8) = dX(1,:); Ke = Ke + B'*D*B*det(Jm);
    end, end
  end
  K(dof,dof) = K(dof,dof) + Ke;
end
tip = find(abs(p(:,1)-Lc)<1e-12); wts = ones(numel(tip),1); wts([1 end]) = 0.5; wts = wts/sum(wts);
F = zeros(2*nn,1); F(2*tip) = -P*wts; fix = find(abs(p(:,1))<1e-12); fd = [2*fix-1; 2*fix]; fr = setdiff(1:2*nn,fd);
u = zeros(2*nn,1); u(fr) = K(fr,fr)\F(fr); dtip = -mean(u(2*tip)); nd = 2*nn;
end
