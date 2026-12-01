function [value,G,stat]=active_ambiguity_budget_loss(S,cfg,records,caps,tau,lambda)
%ACTIVE_AMBIGUITY_BUDGET_LOSS 宽带AF只作预算约束，预算内不继续奖励降低。
% 与active_ambiguity_loss相同的单位能量伸缩与复梯度；仅改变标量罚函数。
% log-sum-exp 采用上界（不减 log 样本数）。
[W,gain]=shape_codebook(S,cfg);D=cfg.L*cfg.sps;U=W/sqrt(D);[T,~]=size(U);
states=unique(records(:,4));A=cell(numel(states),1);V=A;norms=A;gV=A;
for q=1:numel(states)
    nu=states(q);scale=1/(1+nu/cfg.fc);M=max(1,round((T-1)*scale)+1);loc=(0:M-1)'/scale;
    valid=loc<=T-1;row=find(valid);base=floor(loc(valid));fraction=loc(valid)-base;
    A{q}=sparse([row;row],[base+1;min(base+2,T)],[1-fraction;fraction],M,T);
    A{q}=spdiags(exp(2i*pi*nu*(0:M-1)'/cfg.fs),0,M,M)*A{q};
    z=A{q}*U;norms{q}=sqrt(sum(abs(z).^2,1));V{q}=z./norms{q};gV{q}=complex(zeros(size(z)));
end
power=zeros(size(records,1),1);response=complex(power);gU=complex(zeros(size(U)));
for j=1:size(records,1)
    r=records(j,:);q=find(states==r(4));k=r(3);wave=V{q};
    a=(max(1,1-k):min(T,size(wave,1)-k))';b=a+k;
    response(j)=U(a,r(1))'*wave(b,r(2));power(j)=abs(response(j))^2;
end
value=0;weights=zeros(size(power));maxima=zeros(1,2);
for kind=1:2
    ids=records(:,5)==kind;z=power(ids)/caps(kind);largest=max(z);w=exp((z-largest)/tau);total=sum(w);
    upper=largest+tau*log(total);excess=max(0,upper-1);
    value=value+lambda*excess^2;weights(ids)=w/total*2*lambda*excess/caps(kind);
    maxima(kind)=max(power(ids));
end
for j=find(weights>1e-12)'
    r=records(j,:);q=find(states==r(4));k=r(3);wave=V{q};
    a=(max(1,1-k):min(T,size(wave,1)-k))';b=a+k;z=response(j)*weights(j);
    gU(a,r(1))=gU(a,r(1))+wave(b,r(2))*conj(z);
    gV{q}(b,r(2))=gV{q}(b,r(2))+U(a,r(1))*z;
end
for q=1:numel(states)
    wave=V{q};g=gV{q};g=(g-wave.*sum(real(conj(wave).*g),1))./norms{q};
    gU=gU+A{q}'*g;
end
G=shape_adjoint(gU/sqrt(D),W,gain,cfg);stat=struct('CAF',maxima(1),'AAF',maxima(2));
end
