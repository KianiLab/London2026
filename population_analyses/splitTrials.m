function [RRnew,trialinfonew,testTrialInd,RRTraintrial] = splitTrials(RRtrial,trialinfo,ntrials,simul,trialnum)
    
    % Create 1 trial pseudopopulations ntrials times
    % Use simul vector describing which neurons are recorded simultaneously
    % to withold the same trial across simultanously recorded neurons.
    
    
    dataDim=size(RRtrial);
    
    pairs=simul==simul';
    simGroups=unique(pairs,'rows');
    
    RRnew=NaN([dataDim(1:3),ntrials]);
    
    ninfocols=size(trialinfo,4);
    trialinfonew=NaN([dataDim(1:2),ntrials,ninfocols]);
    testTrialInd=zeros(dataDim(1),dataDim(2),ntrials);
    
    if nargout==4
        RRTraintrial=repmat(RRtrial,1,1,1,1,ntrials);
    end
    for i=1:size(simGroups,1)
        trialnumSim=trialnum(simGroups(i,:),:);
        
        subs{1}=repelem(find(simGroups(i,:))',dataDim(3)*ntrials,1);
        subs{2}=ones(dataDim(3)*nnz(simGroups(i,:))*ntrials,1);
        subs{3}=repmat((1:dataDim(3))',nnz(simGroups(i,:))*ntrials,1);
        
        subsinfo{1}=repmat(repelem(find(simGroups(i,:))',ntrials,1),ninfocols,1);
        subsinfo{2}=ones(nnz(simGroups(i,:))*ntrials*ninfocols,1);
        subsinfo{4}=repelem((1:ninfocols)',nnz(simGroups(i,:))*ntrials);
        for j=1:dataDim(2)
            nsim=nnz(simGroups(i,:));
            resampleTest=true(nsim,ntrials);
            testTrial=zeros(nsim,ntrials);
            
            trialids=squeeze(trialinfo(simGroups(i,:),j,:,1)); %trial IDs in simultaneously recorded trials
            trialids(isnan(trialids))=Inf; %This allows unique to work properly
            [uniqueids,~,trialidsnew]=unique(trialids); %Find the unique trial IDs and relabel them 1,2,...
            trialidsnew=reshape(trialidsnew,nsim,dataDim(4));
            
            uniqueids=uniqueids(1:end-1); %Get rid of Inf (NaN) trial ID
            maxtrials=length(uniqueids); %How many trials are there
            
            %Now we make a mapping for each neuron of which row each trial
            %ID is in. Row y does not correspond to the same trial in all
            %neurons.
            
            %First create a new matrix where the first two dimensions are
            %the same size as trialidsnew and the 3rd dimension has a 1
            %corresponding to the location that index. We are in effect
            %creating a matrix consisting of one-hot vectors of length
            %maxtrials.
            %Then for each index, find where the one is (decode the one-hot
            %vectors.
            ind=find(trialidsnew==permute(1:maxtrials,[3,1,2]));
            [x,y,z]=ind2sub([nsim,dataDim(4),maxtrials],ind);
            
            %Assign the results of the decoding to a new matrix. This
            %matrix is a lookup table. Each row contains the location of
            %each (new) trial ID. For example, entry [4,2] is the
            %location of trial with ID 2 on neuron 4.
            trialmap=zeros(nsim,maxtrials);
            trialmap(sub2ind([nsim,maxtrials],x,z))=y;
            
            while any(resampleTest,'all')
%                 maxtrials=max(trialnumSim(any(resampleTest,2),j));
                ntrialsIter=nnz(sum(resampleTest));
%                 testTrialIter=zeros(ntrials,1);

%                 testTrialIter((maxtrials*nresamples+1):end)=randperm(maxtrials,mod(ntrials,maxtrials));
                
%                 testTrialIter=unidrnd(maxtrials,ntrialsIter,1);
                testTrialmap=unidrnd(maxtrials,ntrialsIter,1);
                testTrialmap=repelem(testTrialmap,sum(resampleTest(:,any(resampleTest))),1);
                [neuronids,~]=find(resampleTest(:,any(resampleTest)));
                
                testTrialIter=trialmap(sub2ind(size(trialmap),neuronids,testTrialmap));
                testTrial(resampleTest)=testTrialIter;
                
                resampleTest=testTrial==0;
                
%                 testTrialIter=repelem(testTrialIter,sum(resampleTest));
% 
%                 testTrial(resampleTest)=testTrialIter;
%                 resampleTest=testTrial>trialnumSim(:,j);
            end
            
            subs{2}(:)=j;
            subs{4}=repelem(reshape(testTrial',[],1),dataDim(3),1);
            
            
            inds=sub2ind(dataDim,subs{:});
            
            substrain=repmat(repelem((1:ntrials)',dataDim(3),1),nnz(simGroups(i,:)),1);
            
            if nargout==4
                indsold=sub2ind([dataDim,ntrials],subs{:},substrain);
                RRTraintrial(indsold)=NaN;
            end
            
            subs{4}=substrain;
            inds2=sub2ind([dataDim(1:3),ntrials],subs{:});
            RRnew(inds2)=RRtrial(inds);
            testTrialInd(simGroups(i,:),j,:)=testTrial;
            
            subsinfo{3}=repmat(reshape(testTrial',[],1),ninfocols,1);
            subsinfo{2}(:)=j;
            
            inds=sub2ind([dataDim([1,2,4]),ninfocols],subsinfo{:});
            subsinfo{3}=repmat((1:ntrials)',nnz(simGroups(i,:))*ninfocols,1);
            inds2=sub2ind([dataDim(1:2),ntrials,ninfocols],subsinfo{:});
            trialinfonew(inds2)=trialinfo(inds);
        end
    end
    
end