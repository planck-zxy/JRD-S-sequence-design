function gS = shape_adjoint(gW,W,gain,cfg)
%SHAPE_ADJOINT 包含逐码字能量归一化导数的复梯度反传。
% 梯度约定 dF=2*real(trace(gS'*dS))，与梯度核验脚本一致。
normal=sum(real(conj(W).*gW),1)/(cfg.L*cfg.sps);
g=(gW-W.*normal).*gain;
h=rrc_pulse(cfg.beta,cfg.span,cfg.sps);
gS=complex(zeros(cfg.L,size(W,2)));
for k=1:cfg.L
    rows=(k-1)*cfg.sps+(1:numel(h)); gS(k,:)=h'*g(rows,:);
end
end
