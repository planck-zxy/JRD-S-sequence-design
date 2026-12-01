function [value,G,stat]=local_response_information(S,cfg,reference,parameters)
%LOCAL_RESPONSE_INFORMATION 未知复幅度下的局部时延/宽带频移可辨识性。
% 使用归一化成形波形与两个线性微分算子，去除幅度/公共相位方向。
% 只读波形本身，不读任何目标、噪声、判决标签或应用误差。
[W,gain]=shape_codebook(S,cfg);D=cfg.L*cfg.sps;U=W/sqrt(D);[T,N]=size(U);
e=ones(T,1);At=spdiags([-e,e],[-1,1],T,T)/2;t=(0:T-1)';
Av=spdiags(t/cfg.fc,0,T,T)*At+1i*2*pi*spdiags(t/cfg.fs,0,T,T);
operators={At,Av};q=zeros(2,N);g=complex(zeros(size(U)));value=0;
for k=1:2
    A=operators{k};V=A*U;a=sum(conj(U).*V,1);energy=sum(abs(V).^2,1)-abs(a).^2;
    energy=max(energy,1e-14);q(k,:)=energy;
    if isempty(reference),continue;end
    normalized=energy/reference(k);temperature=parameters(3);
    smallest=min(normalized);weights=exp((smallest-normalized)/temperature);weights=weights/sum(weights);
    smooth=smallest-temperature*log(sum(exp((smallest-normalized)/temperature)));
    coefficient=parameters(1:2);value=value-coefficient(k)*smooth;
    Gq=A'*V-V.*conj(a)-(A'*U).*a;
    g=g-Gq.*(coefficient(k)/reference(k)*weights);
end
G=shape_adjoint(g/sqrt(D),W,gain,cfg);
stat=struct('minimumDelayInformation',min(q(1,:)),'minimumDopplerInformation',min(q(2,:)),'perWord',q);
end
