% Chapitre 6 : des EDP aux systemes algebriques - les trois facons de discretiser
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
fig = figure; tiledlayout(3,1,'Padding','compact','TileSpacing','compact'); x = 0:6; xs = linspace(0,6,200);
% (a) differences finies : valeurs aux noeuds, equation ponctuelle
nexttile; hold on; plot([0 6],[0 0],'k-'); plot(x,0*x,'ko','MarkerFaceColor','w'); plot(x(3:5),0*x(3:5),'ko','MarkerFaceColor','k');
plot(xs,0.55+0.25*sin(xs*0.9),'b-'); stem(x,0.55+0.25*sin(x*0.9),'b','Marker','none','LineStyle',':');
text(3,-0.45,'u_{i}','HorizontalAlignment','center'); text(2,-0.45,'u_{i-1}','HorizontalAlignment','center'); text(4,-0.45,'u_{i+1}','HorizontalAlignment','center');
text(0.1,1.1,'(a) différences finies : l''équation est écrite en chaque nœud','FontSize',8); axis([-0.3 6.3 -0.8 1.4]); axis off;
% (b) volumes finis : bilans sur des mailles
nexttile; hold on; for i = 0:5, rectangle('Position',[i+0.04 -0.25 0.92 0.5],'EdgeColor','k'); end
rectangle('Position',[2.04 -0.25 0.92 0.5],'FaceColor',[0.85 0.85 0.85],'EdgeColor','k'); plot((0:5)+0.5,0*(0:5),'k.','MarkerSize',10);
for xf = [2 3], text(xf,0.5,'\rightarrow','FontSize',15,'HorizontalAlignment','center'); end
text(2,0.95,'F_{i-1/2}','HorizontalAlignment','center'); text(3,0.95,'F_{i+1/2}','HorizontalAlignment','center'); text(2.5,-0.55,'maille i : F_{i+1/2} - F_{i-1/2} = \int s','HorizontalAlignment','center');
text(0.1,1.35,'(b) volumes finis : le bilan est écrit sur chaque maille','FontSize',8); axis([-0.3 6.3 -0.9 1.6]); axis off;
% (c) elements finis : fonctions chapeau
nexttile; hold on; plot([0 6],[0 0],'k-'); for i = 0:6, plot(i,0,'ko','MarkerFaceColor','w'); end
for i = 1:5, plot([i-1 i i+1],[0 1 0],'Color',[0.6 0.6 0.6]); end
plot([2 3 4],[0 1 0],'b-','LineWidth',1.4); text(3,1.12,'\phi_i','HorizontalAlignment','center','Color','b');
text(0.1,1.5,'(c) éléments finis : u_h = \Sigma u_j \phi_j, équation écrite sous forme intégrale','FontSize',8); axis([-0.3 6.3 -0.3 1.7]); axis off;
sauver(fig,'ch06_trois_vues',8.4);
% --- exercices : classification
fprintf('Ex1 u_xx + 4 u_yy = 0 : b^2-4ac = %d (elliptique) ; u_t = u_xx : parabolique ; u_tt = 4 u_xx : hyperbolique (c=2)\n', 0-4*1*4);
fprintf('Ex2 u_xx - 2 u_xy + u_yy = 0 : b^2-4ac = %d (parabolique)\n', 4-4);
fprintf('Ex3 sin(x) u_xx + 2 u_xy + u_yy... discriminant 4-4 sin(x) = %.1f en x = 0 (hyperbolique si >0)\n', 4-4*sin(0));
% --- un probleme minuscule, trois discretisations : -u''=1, u(0)=u(1)=0, N=4 (solution exacte x(1-x)/2)
N = 4; h = 1/N; ue = @(x) x.*(1-x)/2; e = ones(N-1,1);
Kd = spdiags([-e 2*e -e],-1:1,N-1,N-1)/h^2; ud = Kd\ones(N-1,1);                      % DF : 3 noeuds
Ke = spdiags([-e 2*e -e],-1:1,N-1,N-1)/h; ueF = Ke\(h*ones(N-1,1));                     % EF P1 : K = (1/h) tridiag, F = h f
ev = ones(N,1); Kv = spdiags([-ev 2*ev -ev],-1:1,N,N); Kv(1,1) = 3; Kv(N,N) = 3;
uv = (Kv/h)\(h*ones(N,1));                                                            % VF : bilan de maille, Dirichlet a h/2
xn = (1:N-1)'*h; xc = ((1:N)'-0.5)*h;
fprintf('mini DF  noeuds %s : u = %s ; exact %s\n', mat2str(xn',3), mat2str(ud',6), mat2str(ue(xn)',6));
fprintf('mini EF  noeuds %s : u = %s\n', mat2str(xn',3), mat2str(ueF',6));
fprintf('mini VF  centres %s : u = %s ; exact %s ; erreurs %s\n', mat2str(xc',4), mat2str(uv',6), mat2str(ue(xc)',6), mat2str((uv-ue(xc))',3));
fprintf('mini VF  matrice (x h) : diag = %s\n', mat2str(full(diag(Kv))'));
