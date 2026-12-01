function [value,G,stat]=active_ambiguity_loss(S,cfg,records,caps,tau,penalty)
%ACTIVE_AMBIGUITY_LOSS 全扫描最坏响应的工作集损失，宽带伸缩后单位能量。
% records=[templateWord,echoWord,lagSample,fdHz,kind,power]；kind1为互，2为自。
[W,gain]=shape_codebook(S,cfg);D=cfg.L*cfg.sps;U=W/sqrt(D);[T,N]=size(U);
states=unique(records(:,4));transforms=cell(numel(states),1);waves=transforms;norms=transforms;
grad=transforms;gU=complex(zeros(size(U)));power=zeros(size(records,1),1);response=complex(power);
for q=1:numel(states)
    nu=states(q);scale=1/(1+nu/cfg.fc);M=max(1,round((T-1)*scale)+1);loc=(0:M-1)'/scale;
    valid=loc<=T-1;row=find(valid);base=floor(loc(valid));alpha=loc(valid)-base;
    A=sparse([row;row],[base+1;min(base+2,T)],[1-alpha;alpha],M,T);
    A=spdiags(exp(2i*pi*nu*(0:M-1)'/cfg.fs),0,M,M)*A;
    V=A*U;norms{q}=sqrt(sum(abs(V).^2,1));waves{q}=V./norms{q};transforms{q}=A;grad{q}=complex(zeros(size(V)));
end
for j=1:size(records,1)
    r=records(j,:);q=find(states==r(4));V=waves{q};k=r(3);
    a=(max(1,1-k):min(T,size(V,1)-k))';b=a+k;
    z=U(a,r(1))'*V(b,r(2));response(j)=z;power(j)=abs(z)^2;
end
value=0;weights=zeros(size(power));maxima=zeros(1,2);
for kind=1:2
    ids=records(:,5)==kind;z=power(ids)/caps(kind);largest=max(z);
    w=exp((z-largest)/tau);w=w/sum(w);smooth=largest+tau*(log(sum(exp((z-largest)/tau)))-log(nnz(ids)));
    excess=max(0,smooth-1);value=value+smooth+penalty*excess^2;
    weights(ids)=w*(1+2*penalty*excess)/caps(kind);maxima(kind)=max(power(ids));
end
for j=find(weights>1e-12)'
    r=records(j,:);q=find(states==r(4));V=waves{q};k=r(3);
    a=(max(1,1-k):min(T,size(V,1)-k))';b=a+k;z=response(j)*weights(j);
    gU(a,r(1))=gU(a,r(1))+V(b,r(2))*conj(z);
    grad{q}(b,r(2))=grad{q}(b,r(2))+U(a,r(1))*z;
end
for q=1:numel(states)
    V=waves{q};g=grad{q};g=(g-V.*sum(real(conj(V).*g),1))./norms{q};
    gU=gU+transforms{q}'*g;
end
G=shape_adjoint(gU/sqrt(D),W,gain,cfg);stat=struct('CAF',maxima(1),'AAF',maxima(2));
end
