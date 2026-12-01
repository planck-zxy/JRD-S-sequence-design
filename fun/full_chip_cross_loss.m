function [value,G,peak]=full_chip_cross_loss(S,cap,tau,penalty)
%FULL_CHIP_CROSS_LOSS FFT全量非周期互相关的平滑最大值，无工作集遗漏。
% 所有有序异码字对、所有正负码片时延均参与。单位能量输入。
% 复梯度约定dJ=2*real(trace(G'*dS))，正负时延不作方便性抽样。
[L,N]=size(S);nf=2^nextpow2(2*L-1);F=fft(S,nf);
R=complex(zeros(nf,N,N));power=-Inf(nf,N,N);
lag=(-(L-1):L-1)';valid=false(nf,1);valid(mod(lag,nf)+1)=true;
for n=1:N
    R(:,:,n)=ifft(conj(F(:,n)).*F);
    z=abs(R(:,:,n)).^2;z(:,n)=-Inf;z(~valid,:)=-Inf;power(:,:,n)=z;
end
peak=max(power,[],'all');largest=peak/cap;
weight=exp((power/cap-largest)/tau);total=sum(weight,'all');
smooth=largest+tau*log(total);excess=max(0,smooth-1);
value=smooth+penalty*excess^2;
weight=weight/total*(1+2*penalty*excess)/cap;H=fft(weight.*R,[],1);
G=complex(zeros(L,N));
for n=1:N
    echo=ifft(F(:,n).*H(:,:,n),[],1);
    template=ifft(F.*conj(H(:,:,n)),[],1);
    G=G+echo(1:L,:);G(:,n)=G(:,n)+sum(template(1:L,:),2);
end
end
