classdef neuron < handle
    
    properties
        stimes
        stimes_ind
        strials
        stimes_align
        trials
        data
        behavior
        eventsAligned
        pre
        post
        frtrial
        frtimes
        lead
        pseudo
        metrics
        quality
        unitind
    end
    
    methods
        function su = neuron(b,eventsToAlign,spikesortingTable)
            if nargin
                for i=1:length(b.pathspikes)
                    
                    [~,filename,fileext] = fileparts(b.pathao);
                    [startind,endind]=regexp(b.pathspikes,'RAW\d*');
                    lead=[filename,'_',b.pathspikes{i}(startind{i}:endind{i})];
                    
                    leadind=b.pathspikes{i}(startind{i}:endind{i});
                    cluster_class=importspikes(b.pathspikes{i});
                    [su_new,clusters]=neuron.align_spikes(b.tev1_trials,b.tev1,b.begin,...
                            b.aotrial.trial_start_ind(1),cluster_class,eventsToAlign,1);
                    clusters=clusters-1;
                    rowsToSelect=spikesortingTable.Lead==filename & spikesortingTable.Channel==leadind;
                    tableSelection=spikesortingTable(rowsToSelect,2:3);
                    for j=1:length(clusters)
                        for k=1:length(eventsToAlign)
                            unitind=find(tableSelection.Unit==clusters(j));
                            su_new(k,j).quality=tableSelection.Quality(unitind);
                            su_new(k,j).unitind=tableSelection.Unit(unitind);
                        end
                    end
                    for j=1:numel(su_new)
                        su_new(j).lead=lead;
                        su_new(j).behavior=b;
                        su_new(j).eventsAligned=eventsToAlign;
                    end
                     
                    if i==1
                        su=su_new;
                    else
                        su=[su,su_new];
                    end
                end                
            end
        end
        
        
        function su = calcFR(su)
            for i=1:size(su,1)
                for j=1:size(su,2)
                    onesMat=ones(size(su(i,j).data,1),1);
                    if isempty(su(i,j).pre)
                        pre=-4*onesMat;
                        post=4*onesMat;
                    else
                        pre=su(i,j).pre;
                        post=su(i,j).post;
                    end
                    [~,t,~,~,RR_ind]=neuron.psth(su(i,j).data,'bound',...
                        [pre,post],'kernel','alpha','sig',0.2,'T',[-4 4],...
                        'err',2,'binwidth',0.01,'trialtype',onesMat);
                    
                    su(i,j).frtrial=RR_ind{1};
                    su(i,j).frtimes=t;
                end
            end
        end
        
        function [frtrial,trialnum,types,preinds,postinds,pretimes,posttimes,cuminds,leads,quality,trialinfo,infoCols] = extractFRs(su,includedEvents,type,types,pretimes,posttimes,trialinfoIn)
            suEventOrd=arrayfun(@(x) find(su(1).eventsAligned==x),includedEvents);
            
            if nargin<3 || isempty(type)
                type=arrayfun(@(x) ones(size(su(1,x).behavior.trial,1),1),1:size(su,2),'uniformoutput',false);
                types=1;            
            elseif nargin<4 || isempty(types)
                alltype=vertcat(type{:});
                types=unique(alltype(:));
                types(isnan(types))=[];
            end
            ntypes=length(types);
            
            if nargin<5 || isempty(pretimes)
                pretimes=arrayfun(@(z) arrayfun(@(y) arrayfun(@(x) prctile(su(x,z).pre(type{z}(su(x,z).trials)==types(y)),50),suEventOrd),...
                    1:ntypes,'uniformoutput',false),1:size(su,2),'uniformoutput',false);
                pretimes=vertcat(pretimes{:});
                pretimes=max(vertcat(pretimes{:}));
                
                posttimes=arrayfun(@(z) arrayfun(@(y) arrayfun(@(x) prctile(su(x,z).post(type{z}(su(x,z).trials)==types(y)),50),suEventOrd),...
                    1:ntypes,'uniformoutput',false),1:size(su,2),'uniformoutput',false);
                posttimes=vertcat(posttimes{:});
                posttimes=min(vertcat(posttimes{:}));
            end
            
            alltimes=su(1,1).frtimes;
            preinds=discretize(pretimes,alltimes)+1;
            postinds=discretize(posttimes,alltimes);
            cuminds=[0,cumsum(postinds-preinds+1)];
            
            trialnum=arrayfun(@(y) arrayfun(@(x) nnz(intersect(find(type{y}==types(x)),su(1,y).trials)),1:ntypes),...
                1:size(su,2),'uniformoutput',false);
            trialnum=vertcat(trialnum{:});
            
            frtrial=NaN(size(su,2),ntypes,cuminds(end),max(trialnum(:)));
            trialinfo=NaN(size(su,2),ntypes,max(trialnum(:)),2+size(trialinfoIn{1},2));
            infoCols={'index','coh_signed'};
            
            leads=cell(size(su,2),1);
            quality=NaN(size(su,2),1);
            
            for i=1:size(su,2)
                
                leads{i}=su(suEventOrd(1),i).lead;
                quality(i)=su(suEventOrd(1),i).quality;
                
                for k=1:ntypes
                    frtrialind=cell(length(suEventOrd),1);
                    trials=type{i}(su(suEventOrd(1),i).trials)==types(k);
                    trialid=intersect(find(type{i}==types(k)),su(suEventOrd(1),i).trials);
                    for j=1:length(suEventOrd)
                        newtrials=type{i}(su(suEventOrd(j),i).trials)==types(k);
                        if ~isequaln(newtrials,trials)
                            error('Trials across different events do not match')
                        end
                        frtrialind{j}=su(suEventOrd(j),i).frtrial(trials,preinds(j):postinds(j));
                    end
                    %                         frtrialind=arrayfun(@(x,y,z) su(x,i).frtrial(type{i}(su(x,i).trials)==types(k),y:z),suEventOrd,preinds,postinds,'uniformoutput',false);
                    frtrial(i,k,:,1:trialnum(i,k))=horzcat(frtrialind{:})';
                    trialinfo(i,k,1:trialnum(i,k),1)=trialid;
                    trialinfo(i,k,1:trialnum(i,k),2)=su(suEventOrd(1),i).behavior.trial.coh_signed(trialid);
                    trialinfo(i,k,1:trialnum(i,k),3:end)=trialinfoIn{i}(trialid,:);
                end
            end
            
            
            
        end
        
        function [raster,rasterTrials,rasterType,rasterTrialsSorted] = makeRaster(su,doPlot,type,types,colors)
                        
            raster=su.stimes_align(su.stimes_align>su.pre(su.strials) & su.stimes_align<su.post(su.strials));
            rasterTrials=su.strials(su.stimes_align>su.pre(su.strials) & su.stimes_align<su.post(su.strials));
            
            if nargin>2 || doPlot
                rasterType=type(su.trials);
                if nargin<3 && doPlot
                    line(reshape(raster'.*[1;1;NaN],[],1),reshape(rasterTrials'+[0.5;-0.5;NaN],[],1),'color','k')
                else
                    if isempty(types)
                        types=unique(rasterType);
                    end
                    type=type(su.trials);
                    rasterType=zeros(size(raster));
                    rasterTrialsSorted=zeros(size(rasterTrials));
                    offset=0;
                    if doPlot
                        hold on
                        if nargin<5
                            colors=get(gca,'colororder');
                        end
                    end
                    for k=1:length(types)
                        stype=ismember(rasterTrials,find(type==types(k)));
                        rasterType(stype)=types(k);
%                         [oldTrials,~,newTrialInds]=unique(rasterTrials(stype));
                        [oldTrials,~,uniqueTrialInds]=unique(rasterTrials(stype));
                        rasterTrialsSorted(stype)=repelem(find(ismember(find(type==types(k)),oldTrials)),accumarray(uniqueTrialInds,1));
                        rasterTrialsSorted(stype)=rasterTrialsSorted(stype)+offset;
                        offset=offset+nnz(type==types(k));
%                         rasterTrialsSorted(stype)=newTrialInds+offset;
%                         offset=length(oldTrials)+offset;
                        if doPlot
%                             line(reshape(raster(stype)'.*[1;1;NaN],[],1),reshape(rasterTrialsSorted(stype)'+[0.5;-0.5;NaN],[],1),'color',colors(k,:))
                            neuron.plotRaster(raster(stype),rasterTrialsSorted(stype),0,colors(k,:));
                        end
                    end
                end
            end         
        end
        
        
        function su = standardizeTrials(su,includedEvents,includedTrials)
            if nargin>1
                suEventOrd=arrayfun(@(x) find(su(1).eventsAligned==x),includedEvents);
            else
                suEventOrd=1:size(su,2);
            end
            for j=1:size(su,2)
                if nargin<3
                    standardTrials=su(suEventOrd(1),j).behavior.trial.id;
                else
                    standardTrials=includedTrials{j};
                end
                for i=1:length(suEventOrd)
                    standardTrials=intersect(standardTrials,su(suEventOrd(i),j).trials);
                end
                for i=1:size(su,1)
                    trialsToSelect=ismember(su(i,j).trials,standardTrials);
                    su(i,j).data=su(i,j).data(trialsToSelect);
                    su(i,j).trials=intersect(su(i,j).trials,standardTrials);
                    
                    su(i,j).stimes_align=su(i,j).stimes_align(ismember(su(i,j).strials,su(i,j).trials));
                    su(i,j).stimes_ind=su(i,j).stimes_ind(ismember(su(i,j).strials,su(i,j).trials));
                    su(i,j).strials=su(i,j).strials(ismember(su(i,j).strials,su(i,j).trials));
                    [~,~,su(i,j).strials]=unique(su(i,j).strials);
                    if ~isempty(su(i,j).pre)
                        su(i,j).pre=su(i,j).pre(trialsToSelect);
                        su(i,j).post=su(i,j).post(trialsToSelect);
                    end
                end
            end
        end
        
        function su = trialCensor(su,eventOrd,preAdj,postAdj,eventsMatrix)


            for i=1:size(su,2)
                suEventOrd=arrayfun(@(x) find(su(1).eventsAligned==x),eventOrd);
                    
                    trialtimes_orig=su(1,i).behavior.trial.t;
                    trialtimes_prediff_orig=[-5;trialtimes_orig(1:end-1,2)-trialtimes_orig(2:end,1)];
                    trialtimes_postdiff_orig=[trialtimes_orig(2:end,1)-trialtimes_orig(1:end-1,2);5];
                    tev1_trials_orig=su(1,i).behavior.tev1_trials;
                if nargin<5
                    eventsMatrix=ones(length(eventOrd));
                end
                    for ev=1:length(eventOrd)
                        suj=suEventOrd(ev);
                        
                        event_happened_orig=~isnan(tev1_trials_orig);
                        trialtimes_prediff=trialtimes_prediff_orig(su(suj,i).trials,:);
                        trialtimes_postdiff=trialtimes_postdiff_orig(su(suj,i).trials,:);
                        event_happened=event_happened_orig(su(suj,i).trials,eventOrd);
                        event_happened(:,~eventsMatrix(ev,:))=false;
                        tev1_trials=tev1_trials_orig(su(suj,i).trials,eventOrd);
                        
                        switch ev
                            
                            case 1
                                su(suj,i).pre=trialtimes_prediff+preAdj(ev);
                                [row,col]=find(event_happened(:,ev+1:end));
                                nextev=accumarray(row,col,[size(event_happened,1),1],@min,NaN);
                                nextev=nextev+ev;
                                su(suj,i).post=tev1_trials(sub2ind(size(tev1_trials),1:size(tev1_trials,1),nextev'))'+postAdj(ev)-tev1_trials(:,ev);
                                
                            case length(eventOrd)
                                [row,col]=find(event_happened(:,1:ev-1));
                                priorev=accumarray(row,col,[size(event_happened,1),1],@max,NaN);
                                priorev(isnan(priorev))=1;
                                su(suj,i).pre=tev1_trials(sub2ind(size(tev1_trials),1:size(tev1_trials,1),priorev'))'+preAdj(ev)-tev1_trials(:,ev);
                                
                                su(suj,i).post=trialtimes_postdiff+postAdj(ev);
                            otherwise
                                [row,col]=find(event_happened(:,1:ev-1));
                                if size(row,1)==1
                                    row=row';
                                    col=col';
                                end
                                priorev=accumarray(row,col,[size(event_happened,1),1],@max,NaN);
                                su(suj,i).pre=tev1_trials(sub2ind(size(tev1_trials),1:size(tev1_trials,1),priorev'))'+preAdj(ev)-tev1_trials(:,ev);
                                
                                [row,col]=find(event_happened(:,ev+1:end));
                                nextev=accumarray(row,col,[size(event_happened,1),1],@min,NaN);
                                nextev=nextev+ev;
                                su(suj,i).post=tev1_trials(sub2ind(size(tev1_trials),1:size(tev1_trials,1),nextev'))'+postAdj(ev)-tev1_trials(:,ev);
                        end
                        
                    end
            end
        end
        
        function [veltrial,acctrial,veltrial2d,acctrial2d]=extractKinematics(su,preinds,postinds,type,types)
            
            
            
            ntypes=length(types);
                                   
            cuminds=[0,cumsum(postinds-preinds+1)];
            
            trialnum=arrayfun(@(y) arrayfun(@(x) nnz(intersect(find(type{y}==types(x)),su(1,y).trials)),1:ntypes),...
                1:size(su,2),'uniformoutput',false);
            trialnum=vertcat(trialnum{:});
            
            veltrial=NaN(size(su,2),ntypes,cuminds(end),max(trialnum(:)),4);
            acctrial=NaN(size(su,2),ntypes,cuminds(end),max(trialnum(:)),4);
            
            veltrial2d=NaN(size(su,2),ntypes,cuminds(end),max(trialnum(:)),3);
            acctrial2d=NaN(size(su,2),ntypes,cuminds(end),max(trialnum(:)),3);
            
            for i=1:size(su,2)
                responded=su(1,i).behavior.trial.responded;
                trialsToSelect=ismember(find(responded),su(1,i).trials);
                velAlign=su(1,i).behavior.trialResponded.velAlign(trialsToSelect,:,:,:);
                accAlign=su(1,i).behavior.trialResponded.accAlign(trialsToSelect,:,:,:);
                
                velAlign2d=su(1,i).behavior.trialResponded.velAlign2d(trialsToSelect,:,:,:);
                accAlign2d=su(1,i).behavior.trialResponded.accAlign2d(trialsToSelect,:,:,:);
                
                if any(strcmp('respondedReach',su(1,i).behavior.trial.Properties.VariableNames))
                    trials=setdiff(su(1,i).trials,find(su(1,i).behavior.trial.respondedReach));
                else
                    trials=su(1,i).trials;
                end
                for k=1:ntypes
                    veltrialind=arrayfun(@(x,y,z) velAlign(type{i}(trials)==types(k),x,y:z,:),1:4,preinds,postinds,'uniformoutput',false);
                    veltrial(i,k,:,1:trialnum(i,k),:)=permute(squeeze(cat(3,veltrialind{:})),[2,1,3]);
                    
                    veltrialind=arrayfun(@(x,y,z) velAlign2d(type{i}(trials)==types(k),x,y:z,:),1:4,preinds,postinds,'uniformoutput',false);
                    veltrial2d(i,k,:,1:trialnum(i,k),:)=permute(squeeze(cat(3,veltrialind{:})),[2,1,3]);
                    
                    acctrialind=arrayfun(@(x,y,z) accAlign(type{i}(trials)==types(k),x,y:z,:),1:4,preinds,postinds,'uniformoutput',false);
                    acctrial(i,k,:,1:trialnum(i,k),:)=permute(squeeze(cat(3,acctrialind{:})),[2,1,3]);
                    
                    acctrialind=arrayfun(@(x,y,z) accAlign2d(type{i}(trials)==types(k),x,y:z,:),1:4,preinds,postinds,'uniformoutput',false);
                    acctrial2d(i,k,:,1:trialnum(i,k),:)=permute(squeeze(cat(3,acctrialind{:})),[2,1,3]);
                end
            end
            
        end
        
        
    end
    
    methods (Static)
        [R,t,E,pmat,RR_ind,Rstd] = psth(data,varargin) %see psth method file
        
        allData = importSpikesortingData(excelFile);
        
        function [su,clusters]=align_spikes(tev1_trials,tev1,begin,trial_start_ind,cluster_class,event_plot,spikes)
            
            %This function aligns the spikes in each cluster to each of the events in
            %structure b. clusterclass is a nx2 matrix. The first column is a vector of
            %spiketimes. The second column contains an integer corresponding to the
            %index of each cluster.
            
            %b.tev1_trials is a nxm matrix where n is the numbner of trials, and m is
            %the number of relevant events. Each entry is the time of event m on trial
            %n.
            
            su=neuron;
            stimes=cluster_class(:,2) + begin; %spike times converted to seconds
            
            psth_start_num=-10; %absolute cut off before the event for valid spikes
            psth_end_num=10;
            
            %event_plot=[1:6,8,9,10]; %columns of tev1_trials for which to align spikes
            for j=1:length(event_plot)
                if isnan(event_plot(j))
                    continue
                end
                %we will keep only spikes a certain amount of time before and after
                %each event
                psth_start=tev1_trials(:,event_plot(j)) + psth_start_num; %for each trial this is the start time of allowed spikes
                psth_end=tev1_trials(:,event_plot(j))+ psth_end_num; %for each trial this is the end time of allowed spikes
                
                %ntrials=length(unique(su(1).strials));
                clusters=unique(cluster_class(:,1));
                for i=1:length(clusters)
                    %su(j,i) contains data for unit i and event j
                    su(j,i).stimes=stimes(cluster_class(:,1)==clusters(i)); %spike times of each multiunit
                    
                    su(j,i).stimes(su(j,i).stimes<tev1(trial_start_ind))=[]; %get rid of spiketimes before the start of the trial
                    
                    
                    %get rid of spikes outside of the psth_start and psth_end bounds
                    [su(j,i).stimes_ind,su(j,i).strials]=find(bsxfun(@gt,su(j,i).stimes,psth_start')...
                        & bsxfun(@le,su(j,i).stimes,psth_end'));
                    
                    %for each spike in stimes, strials is the trial it is in
                    %stimes_ind is the index within the original stimes vector of each
                    %spike
                    
                    
                    %center the suspikes on each event
                    su(j,i).stimes_align=single(su(j,i).stimes(su(j,i).stimes_ind)-psth_start(su(j,i).strials) + psth_start_num);
                    su(j,i).trials=unique(su(j,i).strials); %which trials have spikes on them
                    
                    if ~isempty(su(j,i).stimes_align)
                        %creat an nx1 structure with field 'times' where each entry
                        %containes the the spike times relative to each event
                        su(j,i).data=cell2struct(mat2cell(su(j,i).stimes_align,histcounts(su(j,i).strials,[su(j,i).trials;su(j,i).strials(end)+0.5])),'times',2);
                    end
                    
                    if spikes==0
                        su(j,i).stimes=[];
                        su(j,i).stimes_align=[];
                        su(j,i).stimes_ind=[];
                        su(j,i).strials=[];
                    end
                    
                end
            end
        end
        
        
        function plotRaster(raster,rasterTrials,xoffset,color)
            line(reshape(raster'+xoffset.*[1;1;NaN],[],1),reshape(rasterTrials'+[0.5;-0.5;NaN],[],1),'color',color)
        end
        
    end
end