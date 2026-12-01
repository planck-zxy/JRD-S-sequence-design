function S = cm_fullcorr_cone_solve(S,cfg,records,opt)
%CM_FULLCORR_CONE_SOLVE Chip-phase descent under Gram and response constraints.
[S,state] = cm_orthogonal_projection(S,1e-11,1000);
if ~state.success
    error('The starting codebook could not be projected onto the Gram constraint.');
end

[f,G] = objective(S);
[L,N] = size(S);
for it = 1:opt.steps
    A = zeros(N*(N-1),L*N);
    row = 0;
    for n = 1:N-1
        for m = n+1:N
            u = conj(S(:,n)).*S(:,m);
            first = (n-1)*L+(1:L);
            second = (m-1)*L+(1:L);
            row = row+1;
            A(row,first) = imag(u);
            A(row,second) = -imag(u);
            row = row+1;
            A(row,first) = -real(u);
            A(row,second) = real(u);
        end
    end

    normal = A*A'+1e-12*eye(size(A,1));
    raw = 2*imag(conj(S).*G);
    g = raw(:);
    g = g-A'*(normal\(A*g));
    d = phase_budget_cone_direction(S,cfg,opt.chipCaps,A,normal,-g,opt.nearBudgetCount);
    slope = g'*d;
    if slope >= -1e-14
        d = -g;
        slope = -g'*g;
    end
    if norm(d) < 1e-12
        break
    end

    step = min(1,opt.phaseLimit/max(abs(d)));
    accepted = false;
    for backtrack = 1:18
        trial = S.*exp(1i*reshape(step*d,L,N));
        [candidate,state] = cm_orthogonal_projection(trial,1e-10,180);
        if state.success
            [fn,Gn] = objective(candidate);
            if fn <= f+1e-4*step*slope
                accepted = true;
                break
            end
        end
        step = step/2;
    end
    if ~accepted
        break
    end
    S = candidate;
    f = fn;
    G = Gn;
end

    function [value,gradient] = objective(book)
        [chip,chipGradient] = full_chip_cross_loss(book,opt.fullCap,opt.fullTemperature,opt.fullPenalty);
        waveLimits = opt.waveSafetyFactor*opt.waveCaps;
        [wave,waveGradient] = active_ambiguity_budget_loss(book,cfg,records,waveLimits,opt.waveTemperature,opt.wavePenalty);
        [values,limitsGradient] = response_constraint_gradients(book,cfg);
        excess = max(0,values./opt.chipCaps-1);
        penalty = opt.chipPenalty;
        value = chip+wave+penalty*sum(excess.^2)+opt.envelopeWeight*values(3)/opt.chipCaps(3);
        gradient = chipGradient+waveGradient;
        for k = 1:3
            gradient = gradient+2*penalty*excess(k)/opt.chipCaps(k)*limitsGradient(:,:,k);
        end
        gradient = gradient+opt.envelopeWeight/opt.chipCaps(3)*limitsGradient(:,:,3);
    end
end
