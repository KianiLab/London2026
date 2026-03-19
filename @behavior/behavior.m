classdef behavior < matlab.mixin.Copyable
    
    % This class loads data from rome files and optionally links
    % time-series electrophysiology recordings and spikesorting data.
    
    properties
        trial  %per trial data
        aotrial %per trial data present in alpha omega (electrophysiology data)
        event_names %names of time-stamped events saved in rome file
        tev1_event_names %names of time-stamped events saved in ephys data
        tev1_trials %trials x events matrix of event times in the ephys data
        pseudo
        tev1 %raw event times vector from alpha omega
        begin %alpha omega time of the start of the recording
        metadata 
        metrics %used to store calculated values
        screen %rome screen structure
    end
    
    properties (Hidden = true)
        path %rome path
        pathao %alpha omega time series path
        pathspikes %spikesorting data path
    end
    
    
    methods
        function b = behavior(path,pathao,pathspikes,hightop)
            %Constructor method
            %Inputs:
            %path, pathao, pathspikes: paths to files (may be empty)
            %hightop: logical with true when the session contained high
            %confidence targets at the top of the screen. False when the
            %high confidence targets were at the bottom of the screen.
            
            b.path=path;
            
            if nargin>1 && ((ischar(pathao) && ~isempty(pathao)) || ~ismissing(pathao))
                b.pathao=pathao;
            end
            if nargin>2 && ((ischar(pathspikes) && ~isempty(pathspikes)) || ~ismissing(pathspikes))
                %if multiple channels are spike sorted, pathspikes is a
                %wildcard
                pathspikes=dir(pathspikes);
                b.pathspikes=arrayfun(@(x) [pathspikes(x).folder,'/',pathspikes(x).name],1:length(pathspikes),'UniformOutput',false);
            end
            
            if nargin>1 && ((ischar(pathao) && ~isempty(pathao)) || ~ismissing(pathao))
                load(pathaao,'CPORT__1','CPORT__1_KHz','CRAW_01_TimeBegin'); %load the messages from rome
                ev1=CPORT__1(2,:); % events recorded by AO
                b.tev1=CPORT__1(1,:)/(CPORT__1_KHz*1000); % event timestamps
                b.begin=CRAW_01_TimeBegin;
                trial_start_ind=find(ev1==21002); %trial start times
                trial_end_ind=find(ev1==21003); %trial end times
                %in case we started recording in the middle of a trial, get rid of an end before a start
                trial_end_ind(trial_end_ind<trial_start_ind(1))=[];
                trial_start_ind(trial_start_ind>trial_end_ind(end))=[];
                
                
                %get the index of the trial ID message
                trial_id_ind=find(ev1==25002); %trial ID message, word 1
                [trial_id_ind_ind,~]=find(bsxfun(@gt,trial_id_ind,trial_start_ind') & bsxfun(@lt,trial_id_ind,trial_end_ind')); %find which trial each ID is in
                
                %get the data message associated with each trial ID message
                trial_num=zeros(1,length(trial_id_ind_ind));
                trial_num(trial_id_ind_ind)=ev1(trial_id_ind(trial_id_ind_ind)+2);
                
                trial_num=trial_num-10000;
                
                % find the events
                b.tev1_event_names={'fp_on','in_fp_wd','targ_on','stim_on','response','stim_off','in_targ_wd','targ_off','feedback'};
                
                
                event_codes=[21004,21100,21006,21010,21012,21011,21102,21007,21013];
                
                events_ind_all=nan(length(trial_num),length(event_codes)); %trials by events
                for i=1:length(event_codes)
                    events_ind=find(ev1==event_codes(i)); %find the index of each event
                    events_ind(events_ind<trial_start_ind(1))=[]; %get rid of those before the start of the first recorded trial
                    events_ind(events_ind>trial_start_ind(end))=[];
                    [events_ind_ind,~]=find(bsxfun(@gt,events_ind,trial_start_ind') & bsxfun(@lt,events_ind,trial_end_ind')); %find which trial each event is in
                    events_ind_all(events_ind_ind,i)=events_ind; %store the events
                end
                % now convert all event indices to event times
                b.tev1_trials=NaN(length(trial_num),length(event_codes));
                event_log=~isnan(events_ind_all);
                b.tev1_trials(event_log)=b.tev1(events_ind_all(event_log));
                
                b.aotrial=table(trial_num',trial_start_ind',trial_end_ind',trial_id_ind_ind,events_ind_all,'variableNames',...
                    {'trial_num','trial_start_ind','trial_end_ind','trial_id_ind_ind','events_ind_all'});
                
            end
            
            load(path);
            
            b.event_names=trial_data{1}.event_name;
            
            id=cellfun(@(x) x.trial_id,trial_data);
            if nargin>1 && ((ischar(pathao) && ~isempty(pathao)) || ~ismissing(pathao))
                r2ao=ismember(id,b.aotrial.trial_num); %get rid of trials without recording data
                trial_data=trial_data(r2ao);
                id=id(r2ao);
            end
            
            rt=cellfun(@(x)x.rt,trial_data);
            confidenceTrial=cellfun(@(x) size(x.targ_pos,1)==4,trial_data);
            resultString=cellfun(@(x)x.result,trial_data,'uniformoutput',false);
            
            noresults=cellfun(@isempty,resultString);
            noresults=find(noresults);
            for i=1:length(noresults)
                resultString{noresults(i)}='NOFIX';
            end
            resultString=string(resultString);
            result=zeros(length(trial_data),1);
            result(resultString=='CORRECT')=1;
            result(resultString=='WRONG')=2;
            result(resultString=='FIXBREAK')=3;
            result(resultString=='NOFIX')=4;
            
            trial_type=string(cellfun(@(x) x.trial_type,trial_data,'uniformoutput',false));
            responded=ismember(result,[1,2]) & trial_type~="reach";
            respondedReach=ismember(result,[1,2]) & trial_type=="reach";
            targ_pos=cellfun(@(x) x.targ_pos,trial_data,'uniformoutput',false);

            
            right = 1;
            if any(cellfun(@(x) x.trial_type=="face",trial_data))
                coh=abs(cellfun(@(x)x.morph_level(1),trial_data));
            else
                coh=cellfun(@(x)x.dot_coh_seq(1),trial_data);
            end
            response=cellfun(@(x)x.response(1),trial_data);
            targ_cor=cellfun(@(x)x.targ_cor(1),trial_data);
            
            coh_signed = coh;
            coh_signed(targ_cor~=right) = -coh_signed(targ_cor~=right);
                        
            confidence=NaN(size(confidenceTrial));
            confidence(responded)=cellfun(@(x)x.confidence,trial_data(responded));
            
            correct=result==1;
            
            event_time=cellfun(@(x) x.event_time,trial_data,'UniformOutput',false);
            event_time=vertcat(event_time{:});

            touchData=cellfun(@(x) x.touch_data,trial_data,'UniformOutput',false);
            targ_window=cellfun(@(x) x.targ_window,trial_data,'UniformOutput',false);
            
            t=cellfun(@(x) [x.start_t,x.end_t],trial_data,'UniformOutput',false);
            t=vertcat(t{:});
            
            targsReach=targ_pos(respondedReach);
            response(respondedReach)=double(cellfun(@(x) abs(atan2(x(2),x(1))),targsReach)<pi/2) + 2*double(cellfun(@(x) abs(atan2(x(2),x(1))),targsReach)>pi/2);
            if nargin<4
                hightop=false;
            end
            if hightop
                confidence(respondedReach)=double(cellfun(@(x) atan2(x(2),x(1)),targsReach)<0) + 2*double(cellfun(@(x) atan2(x(2),x(1)),targsReach)>0);
            else
                confidence(respondedReach)=2*double(cellfun(@(x) atan2(x(2),x(1)),targsReach)<0) + 1*double(cellfun(@(x) atan2(x(2),x(1)),targsReach)>0);
            end

            b.trial=table(id,rt,confidenceTrial,resultString,result,...
                responded,respondedReach,response,targ_cor,coh,coh_signed,confidence,correct,event_time,t,touchData,targ_window);
            
            subLoc=strfind(string(path),"SUB");
            metadata.s=str2double(path((subLoc(1)+3):(subLoc(1)+4)));
            behavior.setgetBlocknum(metadata.s);
            metadata.blocknum=behavior.setgetBlocknum;
            b.metadata=metadata;
            b.screen=screen;
            
            if nargin>1 && ((ischar(pathao) && ~isempty(pathao)) || ~ismissing(pathao))
                ao2r=ismember(b.aotrial.trial_num,b.trial.id); %get rid of trials without rome data
                b.aotrial=b.aotrial(ao2r,:);
                b.tev1_trials=b.tev1_trials(ao2r,:);
            end
            
        end
        
                
        function b = trialCensor(b,trials,eventOrd,preAdj,postAdj,eventsMatrix)
            
            %For analyzing PSTH style data we may want to censor spiking or
            %time-series data that occurs before or after certain events.
            %For example, if we are aligning to two events, a stimulus
            %onset and a response, we may want to exclude the effect of any
            %visual response from the stimulus onset in the PSTH. We would
            %then remove spikes or time-series data beginning some time
            %period (say 100 ms) after the stimulus onset when calculating
            %the stimulus onset PSTH. At the very least, we should exclude
            %information from before the previous event and from after the
            %subsequent event. This method determines the times of the
            %preceding and following events for each event. It then
            %calculates the censorship times using preAdj and postAdj.
            %Inputs
            %   trials: trials to select: vector of trial indices
            %
            %   eventOrd: which events are we selecting, indexed according
            %   to the columns of tev1_trials
            %
            %   preAdj: vector of numbers>=0 corresponding to time in
            %   seconds to censor after the prior event
            %
            %   postAdj: vector of numbers<=0 corresponding to the time in
            %   seconds to censor before the prior event
            %
            %   eventsMatrix: logical matrix of events to consider when
            %   censoring spikes. false indicates not to censor spikes
            %   relative to events. Default behavior censors spikes
            %   relative to adjacent events (matrix of true values).
            %   
            %Outputs (saved to b.metrics)
            %   trials,eventOrd: copies of the inputs
            %   pre, post: censorship times in seconds relative to each
            %   event
            
                
            
            trialtimes_orig=b.trial.t;
            trialtimes_prediff_orig=[-5;trialtimes_orig(1:end-1,2)-trialtimes_orig(2:end,1)];
            trialtimes_postdiff_orig=[trialtimes_orig(2:end,1)-trialtimes_orig(1:end-1,2);5];
            tev1_trials_orig=b.tev1_trials;
            
            if nargin<6
                eventsMatrix=ones(length(eventOrd));
            end
                for ev=1:length(eventOrd)
                    event_happened_orig=~isnan(tev1_trials_orig);
                    trialtimes_prediff=trialtimes_prediff_orig(trials,:);
                    trialtimes_postdiff=trialtimes_postdiff_orig(trials,:);
                    event_happened=event_happened_orig(trials,eventOrd);
                    event_happened(:,~eventsMatrix(ev,:))=false;
                    tev1_trials=tev1_trials_orig(trials,eventOrd);
                    
                    switch ev
                        
                        case 1
                            pre(:,ev)=trialtimes_prediff+preAdj(ev);
                            [row,col]=find(event_happened(:,ev+1:end));
                            nextev=accumarray(row,col,[size(event_happened,1),1],@min,NaN);
                            nextev=nextev+ev;
                            post(:,ev)=tev1_trials(sub2ind(size(tev1_trials),1:size(tev1_trials,1),nextev'))'+postAdj(ev)-tev1_trials(:,ev);
                            
                        case length(eventOrd)
                            [row,col]=find(event_happened(:,1:ev-1));
                            if size(row,1)==1
                                row=row';
                                col=col';
                            end
                            priorev=accumarray(row,col,[size(event_happened,1),1],@max,NaN);
                            priorev(isnan(priorev))=1;
                            pre(:,ev)=tev1_trials(sub2ind(size(tev1_trials),1:size(tev1_trials,1),priorev'))'+preAdj(ev)-tev1_trials(:,ev);
                            
                            post(:,ev)=trialtimes_postdiff+postAdj(ev);
                        otherwise
                            [row,col]=find(event_happened(:,1:ev-1));
                            priorev=accumarray(row,col,[size(event_happened,1),1],@max,NaN);
                            pre(:,ev)=tev1_trials(sub2ind(size(tev1_trials),1:size(tev1_trials,1),priorev'))'+preAdj(ev)-tev1_trials(:,ev);
                            
                            [row,col]=find(event_happened(:,ev+1:end));
                            nextev=accumarray(row,col,[size(event_happened,1),1],@min,NaN);
                            nextev=nextev+ev;
                            post(:,ev)=tev1_trials(sub2ind(size(tev1_trials),1:size(tev1_trials,1),nextev'))'+postAdj(ev)-tev1_trials(:,ev);
                    end
                end
                b.metrics.eventOrd=eventOrd;
                b.metrics.pre=pre;
                b.metrics.post=post;
                b.metrics.trials=trials;
        end
        
        
        function esa=entireSpikeAct(b,fieldnames,doSave,pathbase)
            
            % Calculate the entire spiking activity:
            % 1. High pass filter
            % 2. Full-wave rectification (absolute value)
            % 3. Low pass filter/smooth
            %
            %
            % Inputs
            % fieldnames: Cell array of char representing which fields
            % to calculcate ESA for
            %
            % doSave: logical for whether to save the output
            %
            % pathbase: char for where to save the data
            
            ao_file=b.pathao;
            [~,filename,fileext] = fileparts(ao_file);
                            
            [filtb,filta]=butter(8,300/(44000/2),'high'); %high pass filter
            
            t=0:(1/44000):(19999/44000); % alpha function kernel
            alpha=1/0.2; %width of the kernel (sigma=30)
            wind=alpha^2.*t.*exp(-alpha.*t);
            wind=wind/sum(wind);
            
            if istable(fieldnames)
                fieldnames=fieldnames.Lead(strcmp(filename,fieldnames.PathAO));
                fieldnames=cellfun(@(x) ['C',x],fieldnames,'UniformOutput',false);
                fieldnames=strrep(fieldnames,'RAW','RAW_');
            end
            
            for i=1:length(fieldnames)
                tic
                rawstruct=load(ao_file,fieldnames{i}); %load the raw data
                raw=double(rawstruct.(fieldnames{i}));
                
                if i==1
                    esa=zeros(length(fieldnames),floor((length(raw)-1)/440)+1);
                end
                
                filtsig=filtfilt(filtb,filta,raw);
                fwrfilt=conv(wind,abs(filtsig)); %full wave rectification and low pass filtering
                fwrfilt=fwrfilt(1:length(filtsig));
                esa(i,:)=fwrfilt(1:440:end);
                elapTime=toc;
                disp([num2str(elapTime,'%0.1f'),' sec: ','ESA calculated for SUB',num2str(b.metadata.s),' ',filename,' ',fieldnames{i}]);
            end
            
            fieldnames=cellfun(@(x) x(2:end),fieldnames,'UniformOutput',false);
            fieldnames=strrep(fieldnames,'RAW_','RAW');
            if nargin>2 && doSave
                save([pathbase,'SUB',num2str(b.metadata.s),filename,'_esa',fileext],'esa','fieldnames','-v7.3');
            end
            
        end
        
        
        function [esa_align,fields]=alignESA(b,esaFolder,esaAlignFolder,event_plot,pre,post)
            
            % Align ESA signal to events
            %
            % Inputs
            % 
            % esaFolder: char of where the ESA files are esaAlignFolder
            % (optional): char of where to save the output (can be empty)
            %
            % event_plot (optional): vector of events to align to - each
            % entry corresponds to column of tev1_trials. Default behavior
            % is to select the events in b.metrics.eventOrd
            %
            % pre (optional): for each trial how much data to select before
            % in after in seconds. This should be a negative number or 0.
            % Default behavior is to use pre time from b.metrics.pre
            % (calculated using trialCensor)
            %
            % post (optional); how much data to select after each event.
            % This should be a positive number or 0.
            %
            % subtractBaseline (optional): logical scalar indicating
            % whether to perform baseline subtraction. Default is false
            %
            % usePseudo (optional): logical vector for whether an event is a pseudo
            % event. This is intended for change of
            % mind analysis for comparison of ESA on trials with changes of
            % mind and trials without changes of mind. Default is all false.
            %
            % preadj, postadj: vector of times by which to adjust pre, post.
            %
            %
            % Outputs:
            %
            % esa_align: J x N x M x T array of J events, N trials, M
            % channels, and T times
            %
            % fields: channel names
            
            
            
            % Load the data
            [~,filename,fileext] = fileparts(b.pathao);
            esa=load([esaFolder,'SUB',num2str(b.metadata.s),filename,'_esa',fileext]);
            fields=esa.fieldnames;
            if nargin>6 && subtractBaseline
                esaBaseline=esa.esaBaseline;
            end
            esa=esa.esa;
            
            %Automatic artifact detection based on outliers
            esamu=mean(esa,2);
            esastd=std(esa,[],2);
            arts=abs(esa-esamu)>(6*esastd);
            esa(arts)=NaN;
            
            % Set defaults
            if nargin<4 || isempty(event_plot)
                event_plot=b.metrics.eventOrd;
                pre=b.metrics.pre;
                post=b.metrics.post;
            end
            if nargin<5 || isempty(pre)
                eventsToSelect=ismember(b.metrics.eventOrd,event_plot);
                pre=b.metrics.pre(:,eventsToSelect);
                post=b.metrics.post(:,eventsToSelect);
            end
            tev1_trials=b.tev1_trials(b.metrics.trials,:);
            
            % Bins representing our events to align to. Subtract alpha
            % omega recording start time from event times and multiply by
            % 100 (we used 0.01 second bins for our ESA calculation).
            inds=round((tev1_trials(:,event_plot)-b.begin)*100);
            
            if nargin<8
                usePseudo=false(1,length(event_plot));
            end
            if nnz(usePseudo)>1
                error('Only one pseudo event allowed at this time')
            elseif nnz(usePseudo)==1
                pseudoTrials=ismember(b.metrics.trials,b.pseudo.trials);
                pseudoSubset=ismember(b.pseudo.trials,b.metrics.trials);
            end
            
            % Use at most 3 seconds of before and after data
            pre=max(-3,pre);
            post=min(3,post);
            
            % Pre-allocate
%             esa_align=NaN(length(event_plot),size(tev1_trials,1),size(esa,1),6001);
            esa_align=NaN(length(event_plot),size(tev1_trials,1),size(esa,1),601);
            for j=1:length(event_plot)                
                
                % Convert pre and post to bin index
                preinds=ceil(pre(:,j)*100);
                postinds=floor(post(:,j)*100);
                
                % Get rid of indices that are NaN or outside of the
                % recording
                naninds=isnan(inds(:,j)) | (inds(:,j)+postinds>length(esa)) | (inds(:,j)+preinds<0);
                indsnonan=inds(~naninds,j);
                
                preinds=preinds(~naninds);
                postinds=postinds(~naninds);
                naninds=find(~naninds);
                
                % Move aligned data to esa_align array. This would be
                % faster if done in one step outside of a loop.
                for i=1:length(indsnonan)
                    %esa_align(j,naninds(i),:,(3001+preinds(i)):(3001+postinds(i)))=esa(:,(indsnonan(i)+preinds(i)):(indsnonan(i)+postinds(i)));
                    esa_align(j,naninds(i),:,(301+preinds(i)):(301+postinds(i)))=esa(:,(indsnonan(i)+preinds(i)):(indsnonan(i)+postinds(i)));
                end
                
            end
            
            
            if nargin>2 && ~isempty(esaAlignFolder)
                save([esaAlignFolder,'SUB',num2str(b.metadata.s),filename,'_esaAlign',fileext],'esa_align','fields','-v7.3');
            end
            
        end
        
        function [esatrial,trialnum,fields,trialinfo]=extractEsa(b,esaAlignFolder,pretimes,posttimes,type,types,trialinfoIn)
            
            % This method extracts ESA for multiple events into an array
            % and separates the data by trials and trial types. ESA aligned
            % to multiple events is concatenated.
            
            % Inputs:
            %
            % esaAlignFolder: char indicating path of the aligned ESA
            %
            % pretimes, posttimes: vectors of how much data before and
            % after each event to extract. pretimes are negative or zero an
            % posttimes are positive or zero. See neuron.extractFR for one
            % way to calculate these.
            %
            % type: vector containing the classification of
            % each trial. Vector length is the length of
            % tev1_trials and each entry is a number indicating trial type.
            %
            % types (optional): vector of trial types to process. Default
            % is all unique entries in type. 
            %
            % Outputs
            %
            % esatrial: M x K x T x N array of M channels, K trial types, T
            % times, N trials. Data from multiple events is concatenated in
            % the T dimension. cuminds, preinds, postinds define the data
            % boundarues. This method does not output them since they are
            % output from the analogous method in the neuron class.
            %
            % trialnum: number of trials of each type. The largest entry
            % here is equal to N. When trial counts are unequal, esatrial
            % is padded with NaNs 
            %
            % fields: channel names
            
            [~,filename,fileext] = fileparts(b.pathao);
            esa_align=load([esaAlignFolder,'SUB',num2str(b.metadata.s),filename,'_esaAlign',fileext]);
            fields=esa_align.fields;
            fields=cellfun(@(x) [filename,'_',x],fields,'uniformoutput',false);
            esa_align=esa_align.esa_align;
            
            if nargin<6 || isempty(types)
                types=unique(type);
                types(isnan(types))=[];
            end
            ntypes=length(types);
            
            % Convert times to induces
            alltimes=-3:0.01:3;
            preinds=discretize(pretimes,alltimes)+1;
            postinds=discretize(posttimes,alltimes);
            cuminds=[0,cumsum(postinds-preinds+1)]; %These are the borders of the concatenated data
            
            if iscell(types) %This allows for multi-index types (not currently used). See makeType within extractFRESA function.
                ntypes=cellfun(@length,types);
                
                trialnum=zeros([1,ntypes]);
                                
                typesind=arrayfun(@(x) 1:x, ntypes,'uniformoutput',false);
                typessub=cell(1,length(typesind));
                [typessub{:}]=ndgrid(typesind{:});
                
                typeCombs=arrayfun(@(z) cellfun(@(x,y) x(y(z)),types,typessub),1:numel(typessub{1}),'uniformoutput',false);
                
                
                trialsType=cellfun(@(x) intersect(find(all(type==x,2)),b.metrics.trials),typeCombs,'uniformoutput',false);
                ntrials=cellfun(@length,trialsType);
                trialnuminds=sub2ind([1,ntypes],ones(size(typessub{1})),typessub{:});
                trialnum(trialnuminds)=ntrials;
                
                esatrial=NaN([size(esa_align,3),ntypes,cuminds(end),max(trialnum(:))]);
                
                for k=1:length(trialsType)
                
                esatrialind=arrayfun(@(x) shiftdim(esa_align(x,...
                    ismember(b.metrics.trials,trialsType{k}),:,...
                    preinds(x):postinds(x)),1),...
                    1:length(pretimes),'uniformoutput',false);
                
                typeinds=arrayfun(@(x) typessub{x}(k),1:length(typessub),'uniformoutput',false);
                esatrial(:,typeinds{:},:,1:trialnum(1,typeinds{:}))=permute(cat(3,esatrialind{:}),[2,4,3,1]);
                
                end
                
            else
                % Count trials
                trialnum=arrayfun(@(x) nnz(intersect(find(type==types(x)),b.metrics.trials)),1:ntypes);
                
                % Pre-allocate
                esatrial=NaN(size(esa_align,3),ntypes,cuminds(end),max(trialnum));
                trialinfo=NaN(size(esa_align,3),ntypes,max(trialnum),2+size(trialinfoIn,2));
                
                % Extract data from esa_align into esatrial. This can be
                % done faster in one step without copying the data as the
                % loop below does.
                for k=1:ntypes
                    esatrialind=arrayfun(@(z) shiftdim(esa_align(z,type(b.metrics.trials)==types(k),:,preinds(z):postinds(z)),1),...
                        1:size(esa_align,1),'uniformoutput',false);
                    esatrial(:,k,:,1:trialnum(k))=permute(cat(3,esatrialind{:}),[2,4,3,1]);
                    
                    trialids=intersect(find(type==types(k)),b.metrics.trials);
                    trialinfo(:,k,1:trialnum(k),1)=repmat(permute(trialids,[3,2,1]),size(esa_align,3),1,1);
                    trialinfo(:,k,1:trialnum(k),2)=repmat(permute(b.trial.coh_signed(trialids),[3,2,1]),size(esa_align,3),1,1);
                    trialinfo(:,k,1:trialnum(k),3:end)=repmat(permute(trialinfoIn(trialids,:),[3,4,1,2]),size(esa_align,3),1,1,1);
                end
                
            end
            
            
        end
        
              
        function bcat = vertcat(b1,b2)
            %Overloaded method concatenating two behavior objects
            b1new=copy(b1);
            b2new=copy(b2);
            bcat=copy(b1);
            fields1=b1.trial.Properties.VariableNames;
            fields2=b2.trial.Properties.VariableNames;
            [~,ia,ic]=setxor(fields1,fields2);
            for i=1:length(ic)
                if iscell(b2new.trial.(fields2{ic(i)}))
                    b1new.trial.(fields2{ic(i)})=cell(height(b1.trial),1);
                else
                    b1new.trial.(fields2{ic(i)})=NaN.*ones(height(b1.trial),1);
                end
            end
            for i=1:length(ia)
                if iscell(b1new.trial.(fields1{ic(i)}))
                    b2new.trial.(fields1{ic(i)})=cell(height(b2.trial),1);
                else
                    b2new.trial.(fields1{ia(i)})=NaN.*ones(height(b2.trial),1);
                end
            end
            bcat.trial=vertcat(b1new.trial,b2new.trial);
            bcat.tev1_trials=vertcat(b1new.tev1_trials,b2new.tev1_trials);
            bcat.metadata.s=[b1new.metadata.s,b2new.metadata.s];
            bcat.metadata.blocknum=[b1new.metadata.blocknum,b2new.metadata.blocknum];
        end
        
        function b = removeUnresponded(b)
            b.trial=b.trial(b.trial.responded,:);
        end        
        
        function b = replacePath(b,old,new)
            %change paths in pre-existing structure
            if ~isempty(b.path)
                b.path=replace(b.path,old,new);
            end
            if ~isempty(b.pathao)
                b.pathao=replace(b.pathao,old,new);
            end
            if ~isempty(b.pathspikes)
                b.pathspikes=cellfun(@(x) replace(x,old,new),b.pathspikes,'UniformOutput',false);
            end
        end

    end
    
    methods (Static)
        function out = setgetBlocknum(s)
            %keep track of subject and block numbers. 
            persistent sub
            persistent blocknum
            if nargin
                if any(ismember(sub,s))
                    blocknum(sub==s)=blocknum(sub==s)+1;
                else
                    sub(end+1)=s;
                    blocknum(end+1)=1;
                end
            end
            out=blocknum(end);
        end
        
    end
end