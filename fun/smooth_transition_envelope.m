function [value,G,actualPhi]=smooth_transition_envelope(S,cfg,tau,activeCount)
%SMOOTH_TRANSITION_ENVELOPE 全码字与全部有序过渡的平滑峰包络。
% 与正式Phi相同的块能量下界；平滑只用于产生搜索方向。
% 保留功率最大的activeCount个分支，梯度包括逐码字成形归一化与尾首交叠。
[W,gain]=shape_codebook(S,cfg);[T,N]=size(W);D=size(S,1)*cfg.sps;r=T-D;
tail=W(end-r+1:end,:);head=W(1:r,:);Q=192/log2(N);
[minimum,id]=min(real(tail'*head),[],'all','linear');[n0,m0]=ind2sub([N,N],id);
Emin=Q*D+2*(Q-1)*minimum;
p=abs(W).^2;[power,id]=maxk(p(:),min(activeCount,numel(p)));[row,word]=ind2sub(size(W),id);
records=[zeros(numel(id),1),row,word,zeros(numel(id),1),power];
for n=1:N
    pair=tail(:,n)+head;p=abs(pair).^2;
    [power,id]=maxk(p(:),min(activeCount,numel(p)));[row,m]=ind2sub(size(p),id);
    batch=[ones(numel(id),1),row,repmat(n,numel(id),1),m,power];
    all=[records;batch];[~,keep]=maxk(all(:,5),min(activeCount,size(all,1)));records=all(keep,:);
end
largest=max(records(:,5));weights=exp((records(:,5)-largest)/tau);total=sum(weights);weights=weights/total;
smooth=largest+tau*log(total);value=smooth*Q*D/Emin;actualPhi=largest*Q*D/Emin;
gW=complex(zeros(size(W)));
for j=1:size(records,1)
    row=records(j,2);n=records(j,3);w=weights(j);
    if records(j,1)==0
        gW(row,n)=gW(row,n)+w*W(row,n);
    else
        m=records(j,4);z=w*(tail(row,n)+head(row,m));
        gW(end-r+row,n)=gW(end-r+row,n)+z;gW(row,m)=gW(row,m)+z;
    end
end
gE=complex(zeros(size(W)));gE(end-r+1:end,n0)=head(:,m0)/2;gE(1:r,m0)=gE(1:r,m0)+tail(:,n0)/2;
gW=(Q*D/Emin)*gW-(smooth*Q*D/Emin^2)*2*(Q-1)*gE;
G=shape_adjoint(gW,W,gain,cfg);
end
