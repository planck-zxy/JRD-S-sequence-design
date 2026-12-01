function [W,gain,H] = shape_codebook(S,cfg)
%SHAPE_CODEBOOK 插零与完整RRC卷积，保留两端尾部。
% 每列最终能量为 L*sps，与原冻结实验的每码片平均功率约定一致。
h=rrc_pulse(cfg.beta,cfg.span,cfg.sps); L=size(S,1);
U=complex(zeros((L-1)*cfg.sps+1,size(S,2))); U(1:cfg.sps:end,:)=S;
width=size(U,1)+numel(h)-1; nf=2^nextpow2(width);
V=ifft(fft(U,nf).*fft(h,nf),[],1); V=V(1:width,:);
gain=sqrt(L*cfg.sps./sum(abs(V).^2,1)); W=V.*gain;
if nargout>2
    H=zeros(width,L);
    for k=1:L, H((k-1)*cfg.sps+(1:numel(h)),k)=h; end
end
end
