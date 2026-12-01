function [phi,G]=peak_envelope_gradient(S,cfg)
%PEAK_ENVELOPE_GRADIENT 完整有限块包络上界及激活分支的解析复梯度。
% 原始最大峰与最差相邻交叠能量都反传；不是只惩罚单个码字PAPR。
[W,gain]=shape_codebook(S,cfg);[width,N]=size(W);D=size(S,1)*cfg.sps;
r=width-D;tail=W(end-r+1:end,:);head=W(1:r,:);Q=192/log2(N);
overlap=real(tail'*head);[minimum,at]=min(overlap(:));[n0,m0]=ind2sub([N,N],at);
Emin=Q*D+2*(Q-1)*minimum;assert(Emin>0);
power=abs(W).^2;[raw,at]=max(power(:));gp=complex(zeros(size(W)));gp(at)=W(at);
for n=1:N
 pair=tail(:,n)+head;power=abs(pair).^2;[v,at]=max(power(:));
 if v>raw
  raw=v;[u,m]=ind2sub(size(pair),at);gp(:)=0;
  gp(end-r+u,n)=pair(u,m);gp(u,m)=gp(u,m)+pair(u,m);
 end
end
phi=raw*Q*D/Emin;
if nargout>1
 gn=complex(zeros(size(W)));gn(end-r+1:end,n0)=head(:,m0)/2;gn(1:r,m0)=gn(1:r,m0)+tail(:,n0)/2;
 gw=(Q*D/Emin)*gp-(raw*Q*D/Emin^2)*2*(Q-1)*gn;
 G=shape_adjoint(gw,W,gain,cfg);
end
end
