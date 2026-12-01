function d=row_response_budget_direction(S,cfg,caps,d0)
%ROW_RESPONSE_BUDGET_DIRECTION 公共行相位的近界响应切锥。
% 避免L-BFGS方向在一个峰值预算边界反复回溯而误作无可行改进。
[L,N]=size(S);B=zeros(0,L);
for k=1:cfg.shortLag
    R=S(1:L-k,:)'*S(1+k:L,:);P=abs(R).^2;P(1:N+1:end)=-Inf;
    [powers,ids]=maxk(P(:),min(16,numel(P)));ids=ids(powers>=.99*caps(1));
    for id=ids'
        [n,m]=ind2sub([N,N],id);z=R(n,m);g=zeros(L,1);a=(1:L-k)';b=a+k;
        g(a)=g(a)+2*imag(conj(S(a,n)).*S(b,m)*conj(z));
        g(b)=g(b)+2*imag(conj(S(b,m)).*S(a,n)*z);B(end+1,:)=g'/caps(1);
    end
end
F=fft(S,2^nextpow2(2*L-1));R=ifft(abs(F).^2);P=abs(R(2:L,:)).^2;
[powers,ids]=maxk(P(:),min(16,numel(P)));ids=ids(powers>=.99*caps(2));
for id=ids'
    [k,n]=ind2sub(size(P),id);a=(1:L-k)';b=a+k;z=R(k+1,n);g=zeros(L,1);
    g(a)=g(a)+2*imag(conj(S(a,n)).*S(b,n)*conj(z));
    g(b)=g(b)+2*imag(conj(S(b,n)).*S(a,n)*z);B(end+1,:)=g'/caps(2);
end
high=cfg;high.sps=cfg.envelopeSps;[phi,GP]=peak_envelope_gradient(S,high);
if phi>=.995*caps(3),B(end+1,:)=sum(2*imag(conj(S).*GP),2)'/caps(3);end
d=d0;if isempty(B),return;end
% 极小向内余量抵消相位映射的二阶弯曲；仍以真实预算回溯接受。
H=B*B';H=(H+H')/2+1e-10*eye(size(H));slack=1e-5*max(norm(d0),1e-4);
options=optimoptions('quadprog','Display','off','MaxIterations',100,'OptimalityTolerance',1e-9);
[lambda,~,flag]=quadprog(H,-(B*d0+slack),[],[],[],[],zeros(size(B,1),1),[],[],options);
if flag>0,d=d0-B'*lambda;end
end
