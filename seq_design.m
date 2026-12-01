%% JRD-S sequence design for underwater acoustic ISAC
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'config'),fullfile(root,'fun'));

settings = design_config();
initial = load(fullfile(root,'config','initial_sequences.mat'));

book16 = struct('JRD_S',design_n16(initial.S16,settings));
book256 = struct('JRD_S',design_n256(initial.S256,settings));

save(fullfile(root,'result','N16.mat'),'-struct','book16','-v7');
save(fullfile(root,'result','N256.mat'),'-struct','book256','-v7');
