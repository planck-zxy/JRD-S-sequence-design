function h = rrc_pulse(beta,span,sps)
%RRC_PULSE 有限长度根升余弦脉冲，不依赖通信工具箱。
% beta 为滚降因子，span 为总跨度（码片），sps 为每码片采样点数。
beta=double(beta); span=double(span); sps=double(sps);
t=(-span*sps/2:span*sps/2)'/sps;
h=zeros(size(t)); z=t==0; p=abs(abs(t)-1/(4*beta))<1e-12; k=~(z|p);
u=t(k);
h(k)=(sin(pi*u*(1-beta))+4*beta*u.*cos(pi*u*(1+beta)))./(pi*u.*(1-(4*beta*u).^2));
h(z)=1+beta*(4/pi-1);
h(p)=beta/sqrt(2)*((1+2/pi)*sin(pi/(4*beta))+(1-2/pi)*cos(pi/(4*beta)));
h=h/norm(h); % 脉冲单位离散能量；码字能量在成形模块另行统一。
end
