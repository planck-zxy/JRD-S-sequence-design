function [records,peaks,statePeaks]=find_active_responses(S,cfg,spec,topCount)
%FIND_ACTIVE_RESPONSES 全时延宽带AF最坏响应主动集，逐状态保留topCount条。
% records每行：[模板码字n, 回波码字m, 有符号lagSamples, fdHz, kind, power]
% kind=1为CAF（n~=m），kind=2为AAF（n=m且在主瓣保护矩形之外）。
% 主瓣保护区：|lag|<guardDelayChip*sps 且 |fd|<guardDopplerHz。
% 所有伸缩后码字单独单位能量归一化，不利用插值能量损失降低响应。
% 相关约定：sum(conj(u[n])*v[n+lag])，与本章FFT剖面/目标导数一致。
W=shape_codebook(S,cfg);W=W./sqrt(sum(abs(W).^2,1));N=size(S,2);
records=zeros(0,6);statePeaks=zeros(numel(spec.peakDopplerHz),2);
U=unit_warp(W,0,cfg);
for q=1:numel(spec.peakDopplerHz)
    fd=spec.peakDopplerHz(q);V=unit_warp(W,fd,cfg);
    width=max(size(U,1),size(V,1));nf=2^nextpow2(2*width-1);
    F=fft(U,nf);G=fft(V,nf);lags=(-(width-1):width-1)';
    ix=mod(lags,nf)+1;
    selfMask=~(abs(lags)<spec.guardDelayChip*cfg.sps & abs(fd)<spec.guardDopplerHz);
    bestCross=zeros(0,6);bestAuto=zeros(0,6);
    for n=1:N
        R=abs(ifft(conj(F(:,n)).*G)).^2;R=R(ix,:);
        auto=R(:,n);auto(~selfMask)=-Inf;
        count=min(topCount,nnz(isfinite(auto)));
        if count>0
            [power,k]=maxk(auto,count);
            batch=[repmat(n,count,2),lags(k),repmat(fd,count,1),2*ones(count,1),power];
            bestAuto=keep_top([bestAuto;batch],topCount);
        end
        R(:,n)=-Inf;count=min(topCount,nnz(isfinite(R)));
        [power,k]=maxk(R(:),count);[r,m]=ind2sub(size(R),k);
        batch=[repmat(n,count,1),m,lags(r),repmat(fd,count,1),ones(count,1),power];
        bestCross=keep_top([bestCross;batch],topCount);
    end
    records=[records;bestCross;bestAuto]; %#ok<AGROW>
    statePeaks(q,:)=[max(bestCross(:,6)),max(bestAuto(:,6))];
end
peaks=max(statePeaks,[],1);
end

function best=keep_top(records,count)
[~,order]=maxk(records(:,6),min(count,size(records,1)));best=records(order,:);
end

function V=unit_warp(W,fd,cfg)
scale=1/(1+fd/cfg.fc);N=size(W,2);parts=cell(1,N);count=0;
for k=1:N
    parts{k}=stretch_template(W(:,k),scale,cfg);
    parts{k}=parts{k}/norm(parts{k});count=max(count,numel(parts{k}));
end
V=complex(zeros(count,N));
for k=1:N,V(1:numel(parts{k}),k)=parts{k};end
end
