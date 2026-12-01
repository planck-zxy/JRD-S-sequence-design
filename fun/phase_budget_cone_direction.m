function direction=phase_budget_cone_direction(S,cfg,caps,A,normal,d0,nearCount)
%PHASE_BUDGET_CONE_DIRECTION 在Gram零空间内投影近界预算的下降方向。
% 先把预算相位梯度投到Gram切空间，再解最多几十变量的对偶非负QP；
% 不构造4080维稠密Hessian。这里只是一阶方向，接受仍需回缩及精确检查。
[L,N]=size(S);[values,gradients]=response_constraint_gradients(S,cfg);
if nearCount<=1
    B=reshape(2*imag(conj(S).*gradients),L*N,3)'./caps(:);
    B=B(values(:)>=.995*caps(:),:);
else
    % 收集短延迟互相关中接近上界的响应；有序码对及正时延完整扫描。
    records=zeros(0,5);
    for lag=0:cfg.shortLag
        R=S(1:L-lag,:)'*S(1+lag:L,:);P=abs(R).^2;P(1:N+1:end)=-Inf;
        ids=find(P>=.995*caps(1));[n,m]=ind2sub([N,N],ids);
        records=[records;[n,m,repmat(lag,numel(ids),1),ones(numel(ids),1),P(ids)]]; %#ok<AGROW>
    end
    if size(records,1)>nearCount,[~,keep]=maxk(records(:,5),nearCount);records=records(keep,:);end
    R=ifft(abs(fft(S,2^nextpow2(2*L-1))).^2);P=abs(R(2:L,:)).^2;
    ids=find(P>=.995*caps(2));[lag,n]=ind2sub(size(P),ids);
    auto=[n,n,lag,2*ones(numel(ids),1),P(ids)];
    if size(auto,1)>16,[~,keep]=maxk(auto(:,5),16);auto=auto(keep,:);end
    records=[records;auto];B=zeros(size(records,1),L*N);
    for j=1:size(records,1)
        n=records(j,1);m=records(j,2);lag=records(j,3);kind=records(j,4);
        a=(1:L-lag)';b=a+lag;z=S(a,n)'*S(b,m);G=complex(zeros(L,N));
        G(a,n)=G(a,n)+S(b,m)*conj(z);G(b,m)=G(b,m)+S(a,n)*z;
        phase=2*imag(conj(S).*G);B(j,:)=phase(:)'/caps(kind);
    end
    if values(3)>=.995*caps(3)
        phase=2*imag(conj(S).*gradients(:,:,3));B=[B;phase(:)'/caps(3)];
    end
end
direction=d0;count=size(B,1);
if count>0
    B=B-((B*A')/normal)*A;
    H=B*B';H=(H+H')/2+1e-10*eye(count);y=B*d0;
    options=optimoptions('quadprog','Display','off','MaxIterations',100,'OptimalityTolerance',1e-9);
    [lambda,~,exitflag]=quadprog(H,-y,[],[],[],[],zeros(count,1),[],[],options);
    if exitflag>0
        direction=d0-B'*lambda;
    end
end
end
