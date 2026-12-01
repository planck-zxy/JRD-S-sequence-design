function peak = envelope_bound(S,cfg,sps)
%ENVELOPE_BOUND 枚举全部相邻有序码字组合，并保守计入整包能量归一化。
if nargin<3, sps=cfg.sps; end
high=cfg; high.sps=sps; W=shape_codebook(S,high); stride=cfg.L*sps;
p=size(W,1)-stride; tail=W(end-p+1:end,:); head=W(1:p,:);
cross=min(real(tail'*head),[],'all'); count=192/round(log2(size(S,2)));
energyLower=count*stride+2*(count-1)*cross; peak=max(abs(W).^2,[],'all');
for j=1:size(W,2)
    peak=max(peak,max(abs(tail(:,j)+head).^2,[],'all'));
end
peak=peak*count*stride/energyLower;
end
