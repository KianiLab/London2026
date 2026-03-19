function b = calcMetrics(b,sgn,ind)
    
    if nargin==3 && ~islogical(ind)
        trialsToSelect = false(size(b.trial,1),1);
        trialsToSelect(ind) = true;
    elseif nargin==3 && islogical(ind)
        trialsToSelect = ind;
    elseif nargin<3
        trialsToSelect = true(size(b.trial,1),1);
    end
    
    trialsToSelect = b.trial.responded & trialsToSelect;
%     trialsToSelect = trialsToSelect & b.trial.confidenceTrial==1 & b.tev1_trials(:,10)~=0 & ~isnan(b.tev1_trials(:,10));
    trialsToSelect = trialsToSelect & b.trial.confidenceTrial==1;
    
    if nargin<2 || sgn==1
        response = b.trial.response(trialsToSelect);
        coh = b.trial.coh_signed(trialsToSelect);
    elseif sgn==0
        response = b.trial.correct(trialsToSelect);
        coh = b.trial.coh(trialsToSelect);
    end
    
                rt = b.trial.rt(trialsToSelect);
%     rt=b.tev1_trials(trialsToSelect,10)-b.tev1_trials(trialsToSelect,4);
    
    b.metrics.cohs=unique(coh);
    
    [b.metrics.p,b.metrics.p_se] = calcGroupMean(response==1,coh,b.metrics.cohs,'binary');
    [b.metrics.rt,b.metrics.rt_se] = calcGroupMean(rt,coh,b.metrics.cohs,'continuous');
    
    trialsToSelect = trialsToSelect & b.trial.confidenceTrial==1;
    
    
    if any(trialsToSelect)
        
        
        response = b.trial.correct(trialsToSelect);
        coh = b.trial.coh(trialsToSelect);
        
                        rt = b.trial.rt(trialsToSelect);
%         rt=b.tev1_trials(trialsToSelect,10)-b.tev1_trials(trialsToSelect,4);
        conf = b.trial.confidence(trialsToSelect);
        
        b.metrics.cohsConf=unique(coh);
        
%         tooFewTrials=find(arrayfun(@(x) nnz(coh==x),b.metrics.cohsConf)<5);
%         ct=0;
%         while ~isempty(tooFewTrials) && ct<3
%             disp("Trial count for some coherences is low. Combining coherences, interpret with caution")
%             for i=1:length(tooFewTrials)
%                 coh(coh==b.metrics.cohsConf(tooFewTrials(i)) | ...
%                     coh==b.metrics.cohsConf(tooFewTrials(i)+1))=...
%                     mean(b.metrics.cohsConf([tooFewTrials(i),tooFewTrials(i)+1]));
%             end
%             b.metrics.cohsConf=unique(coh);
%             
%             tooFewTrials=find(arrayfun(@(x) nnz(coh==x),b.metrics.cohsConf)<5);
%             ct=ct+1;
%         end
%         b.metrics.combinedCoh=coh;
        
        for i=1:2
            b.metrics.confCount(i)=nnz(conf==i);
            tooFewTrials=arrayfun(@(x) nnz(coh==x & conf==i),b.metrics.cohsConf)<3;
            [b.metrics.pConf(:,i),b.metrics.p_seConf(:,:,i)] = calcGroupMean(response(conf==i)==1,coh(conf==i),b.metrics.cohsConf,'binary');
            [b.metrics.rtConf(:,i),b.metrics.rt_seConf(:,i)] = calcGroupMean(rt(conf==i),coh(conf==i),b.metrics.cohsConf,'continuous');
            
            if any(tooFewTrials)
                disp('Trial count for some coherence/confidence combinations too low, replaced with NaN');
                b.metrics.pConf(tooFewTrials,i)=NaN;
                b.metrics.p_seConf(tooFewTrials,:,i)=NaN;
                b.metrics.rtConf(tooFewTrials,i)=NaN;
                b.metrics.rt_seConf(tooFewTrials,i)=NaN;
                tooFewInds=find(tooFewTrials);
                for j=1:length(tooFewInds)
                    coh(conf==i & coh==b.metrics.cohsConf(tooFewInds(j)))=NaN;
                end
            end
        end
        
    end
    
    options=statset('nlinfit');
    options.MaxIter=1000;
    if nargin<2 || sgn==1
        cohsPos = b.metrics.cohs>0;
        cohsNeg = b.metrics.cohs<0;
        b.metrics.cohxaxis=sign(b.metrics.cohs).*log2(abs(b.metrics.cohs));
        b.metrics.cohxaxis(b.metrics.cohs==0)=0;
        xaxisShift = max(abs(b.metrics.cohxaxis))+1;
        b.metrics.cohxaxis(cohsPos)=b.metrics.cohxaxis(cohsPos)+xaxisShift;
        b.metrics.cohxaxis(cohsNeg)=b.metrics.cohxaxis(cohsNeg)-xaxisShift;
        
        logfit = Logist_MLEfit(response,coh);
        
        funrt = @(param,x) param(1)./x .* tanh(param(2).*x) + param(3);
        rtfit = nlinfit(coh,rt,funrt,[1,1,0],options);
        
        cohMax = max(abs(coh(coh~=0)));
        cohMin = min(abs(coh(coh~=0)));
        
        xfit = [-cohMax:0.01:-cohMin,cohMin:0.01:cohMax];
        b.metrics.psmfit = 1./(1+exp(-xfit*logfit.final));
        b.metrics.cmffit = funrt(rtfit,xfit);
        
        fitcohsPos = xfit>0;
        fitcohsNeg = xfit<0;
        
        b.metrics.fitxaxis = sign(xfit).*log2(abs(xfit));
        b.metrics.fitxaxis(xfit==0)=0;
        b.metrics.fitxaxis(fitcohsPos)=b.metrics.fitxaxis(fitcohsPos)+xaxisShift;
        b.metrics.fitxaxis(fitcohsNeg)=b.metrics.fitxaxis(fitcohsNeg)-xaxisShift;
        
    elseif sgn==0
        
        xfit=linspace(min(b.metrics.cohs),max(b.metrics.cohs),100);
        b.metrics.psmfit=NaN(2,100);
        b.metrics.cmffit=NaN(2,100);
        
        funrt = @(param,x) param(1)./x .* tanh(param(2).*x) + param(3);
        funp = @(param,x) param(2)./(1+exp(-param(1).*(x)));
        
        for i=1:2
%             responseNonan=response(conf==i);
%             cohNonan=coh(conf==i);
%             responseNonan(isnan(cohNonan))=[];
%             cohNonan(isnan(cohNonan))=[];
%             logfit = Logist_MLEfit(responseNonan,cohNonan);
            logfit = nlinfit(coh(conf==i),response(conf==i),funp,[1 1],options);
%             b.metrics.psmfit(i,:) = 1./(1+exp(-xfit*logfit.final));
            b.metrics.psmfit(i,:) = funp(logfit,xfit);
            
            rtfit = nlinfit(coh(conf==i),rt(conf==i),funrt,[1,1,0],options);
            b.metrics.cmffit(i,:) = funrt(rtfit,xfit);
        end
        b.metrics.fitxaxis=xfit;
        
        
        b.metrics.cohxaxis=log2(abs(b.metrics.cohsConf));
        b.metrics.cohxaxis(b.metrics.cohsConf==0)=0;
        xaxisShift = max(abs(b.metrics.cohxaxis))+1;
        b.metrics.cohxaxis(b.metrics.cohsConf~=0)=b.metrics.cohxaxis(b.metrics.cohsConf~=0)+xaxisShift;
        xfit(xfit~=0)=log2(xfit(xfit~=0))+xaxisShift;
        b.metrics.fitxaxis2=xfit;
    end
    
    
end