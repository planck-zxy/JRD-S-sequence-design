function S = refine_rows(S,cfg,grid,caps,opt,rounds)
%REFINE_ROWS Rescan the ambiguity grid between common row-phase rounds.
[records,opt.waveScales] = find_active_responses(S,cfg,grid,opt.activeCount);
for roundNumber = 1:rounds
    S = row_joint_envelope_solve(S,cfg,records,caps,opt);
    fprintf('  Round %d of %d complete\n',roundNumber,rounds);
    if roundNumber < rounds
        newRecords = find_active_responses(S,cfg,grid,opt.activeCount);
        records = [records; newRecords]; %#ok<AGROW>
        [~,keep] = unique(records(:,1:5),'rows','stable');
        records = records(keep,:);
    end
end
end
