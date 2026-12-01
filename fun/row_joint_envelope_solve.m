function S = row_joint_envelope_solve(F,cfg,records,caps,opt)
%ROW_JOINT_ENVELOPE_SOLVE L-BFGS on the shared row phases.
chip = struct('K',cfg.shortLag,'tauC',opt.chipTemperature,'tauA',opt.chipTemperature, ...
    'cScale',caps(1),'aScale',caps(2),'autoWeight',opt.autoWeight);
envelope = cfg;
envelope.sps = cfg.envelopeSps;
envelope.fs = cfg.fs/cfg.sps*cfg.envelopeSps;

theta = zeros(size(F,1),1);
[f,g,~,S] = evaluate(theta);
hStep = {};
hGradient = {};
rho = [];

for it = 1:opt.steps
    q = g;
    alpha = zeros(numel(rho),1);
    for j = numel(rho):-1:1
        alpha(j) = rho(j)*(hStep{j}'*q);
        q = q-alpha(j)*hGradient{j};
    end
    scale = 1;
    if ~isempty(rho)
        scale = (hStep{end}'*hGradient{end})/max(hGradient{end}'*hGradient{end},eps);
    end
    d = scale*q;
    for j = 1:numel(rho)
        d = d+hStep{j}*(alpha(j)-rho(j)*(hGradient{j}'*d));
    end
    d = -d;
    if g'*d >= 0
        d = -g;
        hStep = {};
        hGradient = {};
        rho = [];
    end
    if opt.budgetTangent
        d = row_response_budget_direction(S,cfg,caps,d);
        if g'*d >= 0
            d = row_response_budget_direction(S,cfg,caps,-g);
        end
    end

    step = min(1,opt.phaseLimit/max(abs(d)));
    slope = g'*d;
    accepted = false;
    for backtrack = 1:18
        proposal = theta+step*d;
        [fn,gn,peaks,Sn] = evaluate(proposal);
        if fn <= f+1e-4*step*slope && peaks.C8 <= caps(1) && peaks.A0 <= caps(2) && peaks.Phi <= caps(3)
            accepted = true;
            break
        end
        step = step/2;
    end
    if ~accepted
        break
    end

    dx = proposal-theta;
    dg = gn-g;
    curvature = dx'*dg;
    if curvature > 1e-12*norm(dx)*max(norm(dg),eps)
        hStep{end+1} = dx; %#ok<AGROW>
        hGradient{end+1} = dg; %#ok<AGROW>
        rho(end+1) = 1/curvature; %#ok<AGROW>
        if numel(rho) > 8
            hStep(1) = [];
            hGradient(1) = [];
            rho(1) = [];
        end
    end
    theta = proposal;
    f = fn;
    g = gn;
    S = Sn;
end

    function [value,gradient,peaks,book] = evaluate(x)
        book = F.*exp(1i*x);
        [vc,GC,peaks] = correlation_peak_loss(book,chip);
        [vw,GW] = active_ambiguity_loss(book,cfg,records,opt.waveScales,opt.waveTemperature,opt.wavePenalty);
        [vp,GP,peaks.Phi] = smooth_transition_envelope(book,envelope,opt.peakTemperature,opt.envelopeActiveCount);
        value = opt.chipWeight*vc+opt.waveWeight*vw+opt.peakWeight*vp/caps(3);
        G = opt.chipWeight*GC+opt.waveWeight*GW+opt.peakWeight*GP/caps(3);
        if ~isempty(opt.informationReference)
            [vi,GI] = local_response_information(book,cfg,opt.informationReference,opt.informationParameters);
            value = value+vi;
            G = G+GI;
        end
        gradient = sum(2*imag(conj(book).*G),2);
    end
end
