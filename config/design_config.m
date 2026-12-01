function p = design_config()
%DESIGN_CONFIG Parameter settings for the two JRD-S codebooks in the manuscript.

% With T_c = sps/fs, f_c*T_c = 15/8 on the construction grid.
p.waveform = struct('L',255,'fs',8000,'fc',3000,'sps',5, ...
    'beta',0.25,'span',10,'shortLag',8,'envelopeSps',30);
p.grid = struct('peakDopplerHz',[-8;0;2;8], ...
    'guardDelayChip',2,'guardDopplerHz',8);

% N = 16 projected chip-phase refinement.
% The recorded run reached its stopping criterion in round four.
p.n16.rounds = 10;
p.n16.steps = 150;
p.n16.activeCount = 64;
p.n16.nearBudgetCount = 1024;
p.n16.phaseLimit = 0.035;
% Historical reference limits in the order C_8, A_0, Phi_30.
p.n16.chipCaps = [0.00085159305938970592, 0.0098680847048211243, 2.3265736496393892];
p.n16.fullCap = 0.010341576466501615;
p.n16.waveCaps = [0.029,0.030];
p.n16.waveSafetyFactor = 0.99;
p.n16.chipPenalty = 6000;
p.n16.envelopeWeight = 0.01;
p.n16.fullTemperature = 0.01;
p.n16.fullPenalty = 10;
p.n16.waveTemperature = 0.006;
p.n16.wavePenalty = 2000;

% N = 256 common row-phase refinement.
p.n256.activeCount = 32;
p.n256.efficiencyRounds = 4;
p.n256.efficiencySteps = 60;
p.n256.informationRounds = 4;
p.n256.informationSteps = 100;
p.n256.efficiencyChipMargin = 1.02;
% Information-stage reference limits for C_8 and A_0.
p.n256.informationChipCaps = [0.011547781978711825, 0.019750943034420796];
p.n256.envelopeSlack = 1 + 1e-9;
p.n256.phaseLimit = 0.08;
p.n256.chipWeight = 0.15;
p.n256.autoWeight = 0.6;
p.n256.chipTemperature = 0.00005;
p.n256.waveWeight = 0.35;
p.n256.waveTemperature = 0.025;
p.n256.wavePenalty = 8;
p.n256.peakWeight = 4;
p.n256.peakTemperature = 0.003;
p.n256.envelopeActiveCount = 512;
p.n256.informationParameters = [0.7,0.1,0.015]; % Delay, Doppler, and temperature.
end
