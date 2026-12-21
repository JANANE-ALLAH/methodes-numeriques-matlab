function sauver(fig,nom,haut,larg)
% Enregistre la figure en PDF vectoriel (haut, larg en cm) : dans livre/figures s'il
% existe a cote du dossier des codes, sinon dans figures/ (cree au besoin).
if nargin < 3, haut = 6.5; end
if nargin < 4, larg = 11.5; end
racine = fileparts(fileparts(mfilename('fullpath')));
d = fullfile(fileparts(racine),'livre','figures');
if ~exist(d,'dir'), d = fullfile(racine,'figures'); if ~exist(d,'dir'), mkdir(d); end, end
set(fig,'Units','centimeters','Position',[2 2 larg haut],'Color','w');
set(findall(fig,'-property','FontSize'),'FontSize',8.5);
for ax = findall(fig,'Type','axes')', ax.Toolbar.Visible = 'off'; ax.Box = 'on'; end
exportgraphics(fig,fullfile(d,[nom '.pdf']),'ContentType','vector');
close(fig);
end
