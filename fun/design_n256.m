function S = design_n256(S,settings)
%DESIGN_N256 Refine common row phases for efficiency and local information.
cfg = settings.waveform;
grid = settings.grid;
opt = settings.n256;

initial = sequence_metrics(S,cfg);
caps = [initial.C8*opt.efficiencyChipMargin, ...
    initial.A0*opt.efficiencyChipMargin, initial.envelopeBound*opt.envelopeSlack];
opt.steps = opt.efficiencySteps;
opt.budgetTangent = false;
opt.informationReference = [];
fprintf('N=256 transition-efficiency refinement\n');
S = refine_rows(S,cfg,grid,caps,opt,opt.efficiencyRounds);

initial = sequence_metrics(S,cfg);
caps = [opt.informationChipCaps, initial.envelopeBound*opt.envelopeSlack];
[~,~,info] = local_response_information(S,cfg,[],opt.informationParameters);
opt.steps = opt.informationSteps;
opt.budgetTangent = true;
opt.informationReference = [info.minimumDelayInformation, info.minimumDopplerInformation];
fprintf('N=256 information refinement\n');
S = refine_rows(S,cfg,grid,caps,opt,opt.informationRounds);
end
