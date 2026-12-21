function lancer(liste)
% Exécute les scripts chapitre par chapitre et garde les sorties dans sorties/.
rep = fileparts(mfilename('fullpath'));
if ~exist(fullfile(rep,'sorties'),'dir'), mkdir(fullfile(rep,'sorties')); end
if nargin < 1, liste = 1:14; end
for i = liste
  nom = sprintf('chap%02d',i); fich = fullfile(rep,'sorties',[nom '.txt']);
  if exist(fich,'file'), delete(fich); end
  diary(fich);
  try, run_script(fullfile(rep,[nom '.m'])); catch e, fprintf('ERREUR : %s\n',e.getReport('basic')); end
  diary off; close all
end
end
function run_script(f)
run(f);
end
