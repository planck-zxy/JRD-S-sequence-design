function [value,G,info] = correlation_peak_loss(S,opt)
%CORRELATION_PEAK_LOSS Smooth short-delay cross and full-delay auto peaks.
[L,N] = size(S);
K = opt.K;
blocks = cell(K+1,1);
P = zeros(N,N,K+1);
for k = 0:K
    C = S(1:L-k,:)'*S(1+k:L,:);
    blocks{k+1} = C;
    q = abs(C).^2;
    q(1:N+1:end) = -Inf;
    P(:,:,k+1) = q;
end
[cs,wc] = logmeanexp(P,opt.tauC);
G = complex(zeros(size(S)));
for k = 0:K
    C = blocks{k+1};
    GC = wc(:,:,k+1).*C/opt.cScale;
    if nnz(GC) < 0.2*numel(GC)
        GC = sparse(GC);
    end
    G(1:L-k,:) = G(1:L-k,:)+S(1+k:L,:)*GC';
    G(1+k:L,:) = G(1+k:L,:)+S(1:L-k,:)*GC;
end

nfft = 2^nextpow2(2*L-1);
F = fft(S,nfft);
r = ifft(abs(F).^2);
a = abs(r(2:L,:)).^2;
[as,wa] = logmeanexp(a,opt.tauA);
coefficient = opt.autoWeight/opt.aScale;
autoTerm = opt.autoWeight*as/opt.aScale;
if coefficient ~= 0
    q = complex(zeros(nfft,N));
    v = coefficient*wa.*r(2:L,:);
    q(2:L,:) = v;
    q(nfft-(1:L-1)+1,:) = conj(v);
    aGrad = ifft(F.*fft(q));
    G = G+aGrad(1:L,:);
end
value = cs/opt.cScale+autoTerm;
info = struct('C8',max(P,[],'all'),'A0',max(a,[],'all'));
end

function [value,w] = logmeanexp(x,tau)
finite = isfinite(x);
largest = max(x,[],'all');
w = zeros(size(x));
w(finite) = exp((x(finite)-largest)/tau);
w(w<1e-200) = 0;
total = sum(w,'all');
value = largest+tau*(log(total)-log(nnz(finite)));
w = w/total;
end
