function [S,info]=cm_orthogonal_projection(S,tolerance,iterations)
%R32_CM_ORTHOGONAL_PROJECTION 恒模集合和复Stiefel集合的交替投影。
% 每次极分解投影恢复列正交，每次相位投影恢复模长1/sqrt(L)。
% 仅在实际Gram残差通过阈值后视为恢复成功，不宣称任意初值都收敛。
[L,N]=size(S);assert(N<=L);S=exp(1i*angle(S))/sqrt(L);
for k=1:iterations
 [U,~,V]=svd(S,'econ');S=exp(1i*angle(U*V'))/sqrt(L);
 residual=norm(S'*S-eye(N),'fro');
 if residual<=tolerance,break;end
end
info=struct('iterations',k,'gramResidual',residual,'success',residual<=tolerance);
end

