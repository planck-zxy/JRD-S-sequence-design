function m = sequence_metrics(S,cfg)
%SEQUENCE_METRICS 全部码字及全部非周期码片时延，统一采用归一化功率。
N=size(S,2); G=S'*S; G(1:N+1:end)=0;
m.C0=max(abs(G).^2,[],'all'); m.C8=m.C0; m.A0=0;
m.auto=zeros(cfg.L,1); m.cross=zeros(cfg.L,1); m.cross(1)=m.C0; m.auto(1)=1;
for lag=1:cfg.L-1
    R=S(1:cfg.L-lag,:)'*S(1+lag:cfg.L,:); self=abs(diag(R)).^2;
    m.auto(lag+1)=max(self); m.A0=max(m.A0,max(self)); R(1:N+1:end)=0;
    m.cross(lag+1)=max(abs(R).^2,[],'all');
    if lag<=cfg.shortLag, m.C8=max(m.C8,m.cross(lag+1)); end
end
m.Cfull=max(m.cross); % 全部非周期时延互相关峰，单独保留域外峰诊断。
m.chipPAPR=cfg.L*max(abs(S).^2,[],'all'); m.envelopeBound=envelope_bound(S,cfg,cfg.envelopeSps);
end
