function [beta,betasplit,r,betarand]=regfr(frstrial,groupPredictor,trialPredictor,nreps,nrand)
    
    %Regress the firing rates at each timepoint in frstrial on a set of
    %predictors (groupPredictor and trialPredictor) with optional two-fold
    %cross-validation or with randomization of trial order to generate
    %random models.
    
    %Inputs
    
    % frstrial: neurons x types x times x trials array of single-trial
    % firing rates
    %
    % groupPredictor: types x (factors+1) matrix of effects coding of the
    % model. This contains an intercept term and the number of factors embedded in types.
    %
    % trialPredictor: neurons x types x trials x attributes  effects coding
    % of additional attributes specified for each trial.
    %
    % nreps: number of times perform a two-fold cross-validation
    %
    % nrand: number of times to randomize trial order to create random
    % models
    
    %Outputs
    %
    % beta: neurons x factors+attributes+1 x times array of regression
    % coefficients
    %
    % betasplit: neurons x factors+attributes+1 x times x nreps x 2 array
    % of beta coefficients for each cross-validation fold
    %
    % r: model rank
    %
    % betarand:  neurons x factors+attributes+1 x nrand x times array of
    % coefficiens for each randomization 
    
    nUnits=size(frstrial,1);
    if nargin<4
        if ~isempty(trialPredictor)
            ntrialpred=size(trialPredictor,4);
        else
            ntrialpred=0;
        end
    else
        if ~isempty(trialPredictor)
            ntrialpred=size(trialPredictor,4);
        else
            ntrialpred=0;
        end
    end
    
    nX=size(frstrial,2)*size(frstrial,4);
    
    beta=NaN(nUnits,size(groupPredictor,2)+ntrialpred,size(frstrial,3));
    
    if nargin>3
        betasplit=NaN(nUnits,size(groupPredictor,2)+ntrialpred,size(frstrial,3),nreps,2);
        r=NaN(nUnits,size(frstrial,3),nreps,2);
    end
    if nargin==5
        if nrand>0
            betarand=NaN(nUnits,size(groupPredictor,2)+ntrialpred,nrand,size(frstrial,3));
        else
            betarand=[];
        end
    end
    
    nonans=~isnan(frstrial);
    nnan=sum(nonans,[2,4]);
    maxtrials=max(nnan,[],3);
    nonantimes=nnan==maxtrials;
    
    frstrial=permute(frstrial,[4,2,3,1]);
    rankvec=permute([1,-1],[1,3,2]);
    opts.RECT=true;
    for i=1:nUnits
    
            indsnonan=find(nonantimes(i,:,:));
            
            nonanlog=permute(nonans(i,:,indsnonan(1),:),[4,2,3,1]);
            nonaninds=find(nonanlog);
            ntypes=sum(nonans(i,:,indsnonan(1),:),4);
            
            y=frstrial(:,:,:,i);
            if ntrialpred
                trialPredictoriter=permute(trialPredictor(i,:,:,:),[3,2,4,1]);
                trialPredictoriter=trialPredictoriter(nonaninds+(0:nX:((ntrialpred-1)*nX)));
            else
                trialPredictoriter=[];
            end
            
                
            X=repelem(groupPredictor,ntypes,ones(1,size(groupPredictor,2)));
            
            
            y=y(nonaninds+(indsnonan'-1)*nX);
            beta(i,:,nonantimes(i,:,:))=[X,trialPredictoriter]\y;
            
            if nargin>3 && ~isempty(nreps)
                ntrials=sum(ntypes);
                ntrialsplit=round(ntrials/2);
                
                for k=1:nreps
                    randinds=randperm(ntrials);
                    Xsub1=X(randinds(1:ntrialsplit),:);
                    Xsub2=X(randinds(ntrialsplit+1:end),:);
                    if all(any(Xsub1(:,2:end)==rankvec),'all') && all(any(Xsub2(:,2:end)==rankvec),'all')
%                         betasplit(i,:,nonantimes(i,:,:),k,1)=...
%                             Xsub1\y(randinds(1:ntrialsplit),:);
%                         betasplit(i,:,nonantimes(i,:,:),k,2)=...
%                             Xsub2\y(randinds(ntrialsplit+1:end),:);
                        %Linsolve is more versatile
                        [betasplit(i,:,nonantimes(i,:,:),k,1),r(i,nonantimes(i,:,:),k,1)]=...
                            linsolve(Xsub1,y(randinds(1:ntrialsplit),:),opts);
                        [betasplit(i,:,nonantimes(i,:,:),k,2),r(i,nonantimes(i,:,:),k,2)]=...
                            linsolve(Xsub2,y(randinds(ntrialsplit+1:end),:),opts);
                    end
                end
            elseif nargin==5 && nrand>0
                ntrials=sum(ntypes);
                ntimes=size(y,2);
                
                yreduced=y-trialPredictoriter*squeeze(beta(i,(size(groupPredictor,2)+1):end,nonantimes(i,:,:)));
                randinds=zeros(ntrials,nrand);
                for j=1:nrand
                    randinds(:,j)=randperm(ntrials);
                end
                
                betaiter=X\reshape(yreduced(randinds,:),ntrials,ntimes*nrand);
                betarand(i,1:size(groupPredictor,2),:,nonantimes(i,:,:))=reshape(betaiter,size(X,2),nrand,ntimes);
            end
            
            naninds=find(~nonantimes(i,:,:));
            if ~isempty(naninds)
                indsnan=find(~nonantimes(i,:,:));
                yall=frstrial(:,:,:,i);
                yall=yall(nonaninds+(indsnan'-1)*nX);
            end
            for j=1:length(naninds)
                nonansiter=permute(nonans(i,:,naninds(j),:),[4,2,3,1]);
                nonanindsiter=nonansiter(nonanlog);
                
                y=yall(nonanindsiter,j);
                Xiter=X(nonanindsiter,:);
                
                
                if ntrialpred
                    trialPredictoriter=permute(trialPredictor(i,:,:,:),[3,2,4,1]);
                    trialPredictoriter=trialPredictoriter(find(nonansiter)+(0:nX:((ntrialpred-1)*nX)));
                else
                    trialPredictoriter=[];
                end
                
                beta(i,:,naninds(j))=[Xiter,trialPredictoriter]\y;
                
                if nargin>3 && ~isempty(nreps)
                    ntypes=sum(nonansiter);
                    ntrials=sum(ntypes);
                    ntrialsplit=round(ntrials/2);
                    
                    for k=1:nreps
                        randinds=randperm(ntrials);
                        Xsub1=X(randinds(1:ntrialsplit),:);
                        Xsub2=X(randinds(ntrialsplit+1:end),:);
                        if all(any(Xsub1(:,2:end)==rankvec),'all') && all(any(Xsub2(:,2:end)==rankvec),'all')
%                             betasplit(i,:,naninds(j),k,1)=...
%                                 Xsub1\y(randinds(1:ntrialsplit),:);
%                             betasplit(i,:,naninds(j),k,2)=...
%                                 Xsub2\y(randinds(ntrialsplit+1:end),:);
                            
                            [betasplit(i,:,naninds(j),k,1),r(i,naninds(j),k,1)]=...
                                linsolve(Xsub1,y(randinds(1:ntrialsplit),:),opts);
                            [betasplit(i,:,naninds(j),k,2),r(i,naninds(j),k,2)]=...
                                linsolve(Xsub2,y(randinds(ntrialsplit+1:end),:),opts);
                            
                        end
                    end
                elseif nargin==5 && nrand>0
                    nonanindsrand=nonanindsiter(randinds);
                    yreduced=NaN(ntrials,1);
                    yreduced(nonanindsiter)=yall(nonanindsiter,j)-trialPredictoriter*beta(i,(size(groupPredictor,2)+1):end,naninds(j))';
                    yrand=yreduced(randinds);
                    yrand=yrand(nonanindsrand(:));
                    yrand=reshape(yrand,nnz(nonanindsiter),nrand);
                    Xrand=X(nonanindsiter,:);
                    betarand(i,1:size(groupPredictor,2),:,naninds(j))=Xrand\yrand;
                end
            end      
    end
    
    if nargin==4 && ~isempty(nreps)
        npred=size(betasplit,2);
        betasplit(repmat(permute(r<npred,[1,5,2,3,4]),1,npred))=NaN;
    end
