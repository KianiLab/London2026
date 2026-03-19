function [acc,accrand] = pop_decode(RRtrial,trialinfo,simul,trialpred,Ncrossval,groups,Nshuff)
    
    %Calculate cross-temporal and cross-variable decoding accuracy. 
    
    %Inputs
    
    % RRtrial: neurons x types x times x trials array of single-trial
    % firing rates
    %
    % trialinfo: neurons x types x trials x attributes array
    %
    % simul: neurons x 1 vector of integers denoting which neurons were
    % recorded together.
    %
    % trialpred: vector of attributes in trialinfo to use to create the
    % decoding model.
    %
    % Ncrossval: number of train/test splits and decoding attempts to
    % perform
    %
    % groups: types x attributes matrix explaining the groups in RRtrial
    %
    % Nshuff: the number of randomizations of the firing rate model on each
    % cross-validation fold
    
    %Outputs
    %
    % acc: times (train) x times (test) x attributes+1 x attributes array
    % of decoding accuracies for different train and test times,
    % cross-variable decoding contingencies.
    %
    % accrand: Nshuff x times (train) x times (test) x attributes array of
    % decoding accuracies for randomzied models. This is only performed for
    % within-variable decoding.
    
    
    dataDim=size(RRtrial);
    
    trialnum=squeeze(sum(any(~isnan(RRtrial),3),4));
    trialinfo_orig=trialinfo;
    ntrialpred=length(trialpred);
    
    %Each decoding model will be calculated from a an array with 2 trial
    %types. We will fit intercept and trial type terms as well as any
    %optional terms supplied in trialpred
    groupPredictor=[1,1;-1,1]';
    nComps=size(groups,2);
    
    acc=NaN(dataDim(3),dataDim(3),nComps+1,nComps);
    classCorr=NaN(Ncrossval,nComps+1,2,dataDim(3),dataDim(3));
    
    if nargin>6 && Nshuff>0
        accrand=zeros(Nshuff,dataDim(3),dataDim(3),nComps);
        randnan=zeros(Nshuff,dataDim(3),dataDim(3),nComps);
    else
        Nshuff=0;
    end
    
    
    for j=1:nComps                       
        
        %Ff we are decoding more than one variable, then the data is split
        %multiple ways. Combine the data so that we are working on one
        %variable at a time.
        if dataDim(2)>2
            otherCond=setxor(1:nComps,j); %what are the other variables (that we are not decoding)
        end
            
        if dataDim(2)>2
            %Create RRtrialnew which has only 2 trial types (columns)
            %corresponding to the variable being decoded.
            [RRtrialnew,trialnumnew,trialinfonew]=combineGroups(RRtrial,trialnum,trialinfo_orig,groups(:,j));
            
            subSamp=~any(trialnumnew<2,2);
            RRtrialnew=RRtrialnew(subSamp,:,:,:);
            trialnumnew=trialnumnew(subSamp,:);
            trialinfonew=trialinfonew(subSamp,:,:,:);
            simulnew=simul(subSamp);
        end
        
        for n=1:Ncrossval
            
            %Create single trial pseudo-population to use as the testing
            %set (RRTest) and leave the remaining trials in RRTraintrial
            if dataDim(2)==2
                [RRTest,~,~,RRTraintrial]=splitTrials(RRtrial,trialinfo_orig,1,simul,trialnum);
                [RRTraintrial,trialinfo]=removenan(RRTraintrial,trialinfo_orig,trialnum);
            else
                [RRTest,trialinfotest,~,RRTraintrial]=splitTrials(RRtrialnew,trialinfonew,1,simulnew,trialnumnew);
                [RRTraintrial,trialinfo]=removenan(RRTraintrial,trialinfonew,trialnumnew);
            end
            
            %Fit firing rate models for each time point in RRTraintrial.
            
            if ntrialpred
                %Pull trial attributes from trialinfo to enable the same model
                %to be fit regardless of the trial type repressented in
                %RRTraintrial
                [beta,~,~,betarand]=regfr(RRTraintrial,groupPredictor,trialinfo(:,:,:,trialpred(otherCond)),[],Nshuff);
            else
                [beta,~,~,betarand]=regfr(RRTraintrial,groupPredictor,[],[],Nshuff);
            end

            %Predicted firing rate for each pseudo-population (RRTest). Use
            %the attributes of trials in the pseudo-population to control
            %for the fact that the pseudo-population is calculated with
            %respect to only 1 variable. For example, if we are decoding
            %confidence, the pseudo-population contains a set of high
            %confidence trials that may vary in their choice and outcome.
            %We can correct for this by fitting the expected firing rate
            %for the confidence/choice/outcome combination.
            pred=beta(:,1,:)+sum(permute(beta(:,3:end,:),[1,4,3,2]).*trialinfotest(:,:,:,trialpred(otherCond)),4);
            
            %Calculate residual under the model.
            resid=permute(RRTest,[1,2,4,3])-pred;
            
            %Project the residual onto each regression vector.
            proj=pagemtimes(permute(beta,[2,1,3,4]),resid);
            
            %The sign of the projection determines the trial
            %classification.
            
            classCorriter=double(sign(proj)==[-1,1]);
            classCorriter(repmat(permute(any(isnan(RRTest),[1,2]),[1,2,4,3]),size(beta,2),2,dataDim(3),1))=NaN;
            classCorriter=squeeze(classCorriter);
            classCorr(n,:,:,:,:)=classCorriter;
                       
            
            
            if Nshuff
                % Repeat the above for the randomized coding models. For
                % computational efficiency we structure the code a little
                % differently.
                % Calculate the residuals under the reduced model consisting
                % of only the intercept (equivalent to centering) and then
                % project onto the coding axis: (b*(X-b0)). Here beta
                % is the second column of beta and b0 is the first column.
                % Cross-temporal decoding and randomization b*(X-b0)
                % requires singleton expansion. b*X - b*b0 is the same but
                % requires less singleton expansion (i.e. is faster).
                betarand=permute(betarand,[1,2,4,5,3]);
                betaRRTest=pagemtimes(permute(betarand(:,2,:,:,:),[2,1,3,4,5]),permute(RRTest,[1,2,4,3])); %b*X
                predrand=betarand(:,1,:,:,:)+sum(permute(beta(:,3:end,:),[1,4,3,2]).*trialinfotest(:,:,:,trialpred(otherCond)),4);
                betaprod=pagemtimes(permute(betarand(:,2,:,:,:),[2,1,3,4,5]),predrand); %b*b0
                proj=betaRRTest-betaprod; %b*X -b*b0
                
                classCorriter=double(sign(proj)==[-1,1]);
                classCorriter(repmat(permute(any(isnan(RRTest),[1,2]),[1,2,4,3]),1,2,dataDim(3),1,Nshuff))=NaN;

                accranditer=permute(mean(classCorriter,2),[5,3,4,1,2]);

                accrand(:,:,:,j)=accrand(:,:,:,j)+accranditer;
                randnan(:,:,:,j)=randnan(:,:,:,j)+double(~isnan(accranditer));
            end
            
        end
        acc(:,:,[1,j+1,otherCond+1],j)=permute(mean(mean(classCorr,3),1,'omitnan'),[4,5,2,1,3]);
    end
    if Nshuff
        accrand=accrand./randnan;
    end
    
    
end

function [RRtrial,trialinfo] = removenan(RRtrial,trialinfo,trialnum)
    dataDim=size(RRtrial);
    
    for i=1:dataDim(1)
        for j=1:dataDim(2)
            nonans=any(~isnan(RRtrial(i,j,:,:)),3);
            RRtrial(i,j,:,1:(trialnum(i,j)-1))=RRtrial(i,j,:,nonans);
            trialinfo(i,j,1:(trialnum(i,j)-1),:)=trialinfo(i,j,nonans,:);
        end
    end
    
end

function [RRtrialnew,trialnumnew,trialinfonew]=combineGroups(RRtrial,trialnum,trialinfo,groups)
    dataDim=size(RRtrial);
    
    groupVals=unique(groups);
    ngroups=length(groupVals);
    trialnumnew=zeros(dataDim(1),ngroups);
    for k=1:ngroups
        trialnumnew(:,k)=sum(trialnum(:,groups==groupVals(k)),2);
    end
    RRtrialnew=NaN([dataDim(1),ngroups,dataDim(3),max(trialnumnew,[],'all')]);
    trialinfonew=NaN([dataDim(1),ngroups,max(trialnumnew,[],'all'),size(trialinfo,4)]);    
    for k=1:ngroups
        rowInd=find(groups==groupVals(k));
        for i=1:dataDim(1)
            ct=0;
            for j=1:length(rowInd)
                RRtrialnew(i,k,:,ct+(1:trialnum(i,rowInd(j))))=RRtrial(i,rowInd(j),:,1:trialnum(i,rowInd(j)));
                trialinfonew(i,k,ct+(1:trialnum(i,rowInd(j))),:)=trialinfo(i,rowInd(j),1:trialnum(i,rowInd(j)),:);
                ct=ct+trialnum(i,rowInd(j));
            end
        end
    end
    
end