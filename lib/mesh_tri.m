function [p,t] = mesh_tri(a,b,nx,ny)
% Maillage triangulaire structure du rectangle [0,a]x[0,b] : nx*ny carres coupes en deux triangles.
x = linspace(0,a,nx+1); y = linspace(0,b,ny+1); [X,Y] = ndgrid(x,y); p = [X(:) Y(:)];
id = @(i,j) i + (nx+1)*(j-1); [I,J] = ndgrid(1:nx,1:ny);
n1 = id(I,J); n2 = id(I+1,J); n3 = id(I+1,J+1); n4 = id(I,J+1);
t = [n1(:) n2(:) n3(:); n1(:) n3(:) n4(:)];
end
