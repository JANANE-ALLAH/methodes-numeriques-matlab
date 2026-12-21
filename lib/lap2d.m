function A = lap2d(m)
% Laplacien 2D (5 points, h=1) sur une grille m x m, matrice creuse m^2 x m^2.
e = ones(m,1); T = spdiags([-e 2*e -e],-1:1,m,m); I = speye(m);
A = kron(I,T) + kron(T,I);
end
