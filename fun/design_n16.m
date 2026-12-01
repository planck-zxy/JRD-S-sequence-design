function best = design_n16(S,settings)
%DESIGN_N16 Project chip-phase updates and select the best round endpoint.
cfg = settings.waveform;
grid = settings.grid;
opt = settings.n16;

records = find_active_responses(S,cfg,grid,opt.activeCount);
best = S;
bestScore = Inf;

for roundNumber = 1:opt.rounds
    S = cm_fullcorr_cone_solve(S,cfg,records,opt);
    [newRecords,peaks] = find_active_responses(S,cfg,grid,opt.activeCount);
    metrics = sequence_metrics(S,cfg);
    chipValues = [metrics.C8, metrics.A0, metrics.envelopeBound];
    ratios = [chipValues./opt.chipCaps, metrics.Cfull/opt.fullCap, peaks./opt.waveCaps];
    score = max(ratios);
    if score < bestScore
        best = S;
        bestScore = score;
    end
    fprintf('N=16 round %d, worst metric-to-limit ratio %.6g\n',roundNumber,score);
    if score <= 1
        break
    end
    records = [records; newRecords]; %#ok<AGROW>
    [~,keep] = unique(records(:,1:5),'rows','stable');
    records = records(keep,:);
end
end
