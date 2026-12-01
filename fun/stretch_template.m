function p = stretch_template(x,scale,cfg)
%STRETCH_TEMPLATE 宽带多普勒模型，同时包含包络伸缩和载波旋转。
count=max(1,round((size(x,1)-1)*scale)+1); t=(0:count-1)';
fd=cfg.fc*(1/scale-1);
p=interp1((0:size(x,1)-1)',x,t/scale,'linear',0).*exp(2i*pi*fd*t/cfg.fs);
end
