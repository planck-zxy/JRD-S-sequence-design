function [values,gradients]=response_constraint_gradients(S,cfg)
%RESPONSE_CONSTRAINT_GRADIENTS 三个精确峰值及其激活复梯度。
[L,N]=size(S);peak=-Inf;GC=complex(zeros(size(S)));
for k=0:cfg.shortLag
    A=S(1:L-k,:);B=S(1+k:L,:);R=A'*B;P=abs(R).^2;P(1:N+1:end)=-Inf;
    [p,id]=max(P,[],'all','linear');
    if p>peak
        peak=p;[n,m]=ind2sub([N,N],id);z=R(n,m);GC(:)=0;
        GC(1:L-k,n)=B(:,m)*conj(z);GC(1+k:L,m)=GC(1+k:L,m)+A(:,n)*z;
    end
end
nf=2^nextpow2(2*L-1);R=ifft(abs(fft(S,nf)).^2);P=abs(R(2:L,:)).^2;
[auto,id]=max(P,[],'all','linear');[k,n]=ind2sub(size(P),id);z=R(k+1,n);GA=complex(zeros(size(S)));
GA(1:L-k,n)=S(1+k:L,n)*conj(z);GA(1+k:L,n)=GA(1+k:L,n)+S(1:L-k,n)*z;
envelopeCfg=cfg;
if isfield(cfg,'envelopeSps')
    % 联合精修直接使用最终验收的过采样网格；不再以旧5倍预算替代。
    envelopeCfg.fs=cfg.fs/cfg.sps*cfg.envelopeSps;envelopeCfg.sps=cfg.envelopeSps;
end
[phi,GP]=peak_envelope_gradient(S,envelopeCfg);values=[peak,auto,phi];gradients=cat(3,GC,GA,GP);
end
