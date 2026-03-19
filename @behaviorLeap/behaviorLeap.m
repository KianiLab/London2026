classdef behaviorLeap < behavior
    
    %Child class of behavior with additional methods for touch data.
    
    properties
        %we keep the properties from behavior and add these as well
        trialResponded %data per each (non-Reach) responded trial
        trialRespondedReach %data per each responded Reach trial
    end
    
    methods
        function b = behaviorLeap(varargin)
            %Constructor method
            %Calls behavior constructor and then continues with subclass
            %specific methods.
            %Inputs:
            %   path: path to rome file
            %   pathao: path to time-series electrophysiology file
            %   pathspikes: path to spikesorting data
            
            %Optional inputs (name/value pairs)
            %   hightop: whether the sessions contained high confidence
            %   targets at the top or bottom of the screen (true for top).
            %   Default is false.
            %
            %   adjustTargs: sometimes the subject cannot reach the targets
            %   on the screen but clearly meant to make certain responses.
            %   Ideally in these cases, the targets should be moved or the
            %   calibration repeated. If this was not done, we can do a
            %   post-hoc correction to analyze the session. However,
            %   feedback information was not given on trials where the
            %   subject did not reach the target. I HAVE NOT DEALT WITH
            %   THIS YET. Set this parameter to true adjust the targets and
            %   determine what the subjects responses would have been with
            %   the adjusted targets. Default is false.
            %
            %   adjTargRadius: Scalar factor by which to increase the target
            %   radius. Default is 1. Only applied if adjustTargs is true.
            %   adjTargCenter: Scalar factor by which to move the target
            %   closer to the center of the screen. Default is 1. Only
            %   applid if adjustTargs is true.
            
            p=inputParser;
            addRequired(p,'path');
            addOptional(p,'pathao',string(missing),@(x) isstring(x) | ischar(x));
            addOptional(p,'pathspikes',string(missing),@(x) isstring(x) | ischar(x));
            addParameter(p,'hightop',0);
            parse(p,varargin{:});
            path=p.Results.path;
            pathao=p.Results.pathao;
            pathspikes=p.Results.pathspikes;
            hightop=p.Results.hightop;

            
            varargin={path,pathao,pathspikes,hightop};
            
            b=b@behavior(varargin{:});
            
            touchData=b.trial.touchData;
            t=b.trial.t;
            event_time=b.trial.event_time;
                        
            
            
          
            touchData=b.trial.touchData(b.trial.responded); %extract touchData for the responded trials
            for i=1:length(touchData)
                touchData{i}=touchData{i}(~isnan(touchData{i}(:,6)),:); %remove timepoints where the hand was not detected
                touchData{i}(:,8)=(touchData{i}(:,8)-touchData{i}(1,8))/1000; %these are times from the leap controller clock. Normalize them to the first detected timepoint.
            end
            responded=b.trial.responded;
            
            
            %Next we calculate some values based on the touchData. To
            %calculate speed and acceleration we need to smooth the data.
            %To do this we need equally spaced timepoints. First we
            %interpolate the data to make sure this is the case.
            
            touchInterp2d=cell(length(touchData),1);
            touchInterp=cell(length(touchData),1);
            vel=cell(length(touchData),1);
            
            wind=normpdf(0:50,0,10)'; %half gaussian smoothing kernal with 10 bin standard deviation
            wind=wind/sum(wind);
            for i=1:length(touchData)
                touchInterp{i}=interp1(touchData{i}(:,8),touchData{i}(:,3:5),0:9.1:touchData{i}(end,8));
                touchInterp2d{i}=interp1(touchData{i}(:,8),touchData{i}(:,1:2),0:9.1:touchData{i}(end,8));
                vel{i}=conv(wind,sqrt(sum(diff(touchInterp{i}(:,1:3)).^2,2))/9.1); %magnitude velocity (speed)
%                 vel{i}=conv(sqrt(sum(diff(touchInterp{i}(:,1:3)).^2,2))/9.1,wind,'same');
            end
            velVector=cellfun(@(x) [conv(wind,diff(x(:,1))),conv(wind,diff(x(:,2)))],touchInterp2d,'UniformOutput',false); %vector velocity
%             velVector=cellfun(@(x) [conv(diff(x(:,1)),wind,'same'),conv(diff(x(:,2)),wind,'same')],touchInterp2d,'UniformOutput',false);
            vel2dangle=cellfun(@(x) atan2(x(:,2),x(:,1)),velVector,'uniformoutput',false); %angle of velocity
            
            frame1=cellfun(@(x) x(1,6),touchData); %time of the first frame of position data in rome time
            stimoffind=arrayfun(@(x,y) discretize(x,0:9.1:y{1}(end,8)),(event_time(responded,4)-(frame1-t(responded,1)))*1000,touchData);
            %during which frame of position informatoin did the stimulus
            %turn off
            
            velmat=NaN(length(vel),401);
            %matrix of the velocity on each trial entered on the stimulus
            %offset, sometimes there are fewer than 200 position points
            %before and after. replaced these with NaN
            for i=1:length(vel)
                startind=max(stimoffind(i)-200,1);
                endind=min(stimoffind(i)+200,length(vel{i}));
                velmat(i,(startind-stimoffind(i)+201):(endind-stimoffind(i)+201))=vel{i}(startind:endind);
            end
            
            %smooth and calculate acceleration matrix
            velmatsmooth=arrayfun(@(x) conv(wind,velmat(x,:)),1:size(velmat,1),'uniformoutput',false);
%             velmatsmooth=arrayfun(@(x) conv(velmat(x,:),wind,'same'),1:size(velmat,1),'uniformoutput',false);
            velmatsmooth=vertcat(velmatsmooth{:});
            accmat=diff(velmatsmooth,1,2);
            accmat=accmat(:,1:400);
            
            %save
            b.trialResponded=table(frame1,stimoffind,touchData,touchInterp2d,touchInterp,vel,velVector,vel2dangle,velmat,accmat);
            
            %do the same for reach trials
            touchData=b.trial.touchData(b.trial.respondedReach);
            t=b.trial.t;
            event_time=b.trial.event_time;
            
            for i=1:length(touchData)
                touchData{i}=touchData{i}(~isnan(touchData{i}(:,6)),:);
                touchData{i}(:,8)=(touchData{i}(:,8)-touchData{i}(1,8))/1000;
            end
            responded=b.trial.respondedReach;
            
            touchInterp2d=cell(length(touchData),1);
            touchInterp=cell(length(touchData),1);
            vel=cell(length(touchData),1);
            
            wind=normpdf(0:50,0,10)';
            wind=wind/sum(wind);
            for i=1:length(touchData)
                touchInterp{i}=interp1(touchData{i}(:,8),touchData{i}(:,3:5),0:9.1:touchData{i}(end,8));
                touchInterp2d{i}=interp1(touchData{i}(:,8),touchData{i}(:,1:2),0:9.1:touchData{i}(end,8));
                vel{i}=conv(wind,sqrt(sum(diff(touchInterp{i}(:,1:3)).^2,2))/9.1);
%                 vel{i}=conv(sqrt(sum(diff(touchInterp{i}(:,1:3)).^2,2))/9.1,wind,'same');
            end
            velVector=cellfun(@(x) [conv(wind,diff(x(:,1))),conv(wind,diff(x(:,2)))],touchInterp2d,'UniformOutput',false);
%             velVector=cellfun(@(x) [conv(diff(x(:,1)),wind,'same'),conv(diff(x(:,2)),wind,'same')],touchInterp2d,'UniformOutput',false);
            vel2dangle=cellfun(@(x) atan2(x(:,2),x(:,1)),velVector,'uniformoutput',false);
            
            frame1=cellfun(@(x) x(1,6),touchData);
            targonind=arrayfun(@(x,y) discretize(x,0:9.1:y{1}(end,8)),(event_time(responded,2)-(frame1-t(responded,1)))*1000,touchData);
            
            velmat=NaN(length(vel),401);
            for i=1:length(vel)
                startind=max(targonind(i)-200,1);
                endind=min(targonind(i)+200,length(vel{i}));
                velmat(i,(startind-targonind(i)+201):(endind-targonind(i)+201))=vel{i}(startind:endind);
            end
            
            velmatsmooth=arrayfun(@(x) conv(wind,velmat(x,:)),1:size(velmat,1),'uniformoutput',false);
%             velmatsmooth=arrayfun(@(x) conv(velmat(x,:),wind,'same'),1:size(velmat,1),'uniformoutput',false);
            velmatsmooth=vertcat(velmatsmooth{:});
            accmat=diff(velmatsmooth,1,2);
            accmat=accmat(:,1:400);
            
            b.trialRespondedReach=table(frame1,targonind,touchData,touchInterp2d,touchInterp,vel,velVector,vel2dangle,velmat,accmat);
        end
        
        
        function bcat = vertcat(b1,b2)
            %Overloaded method for concatenating two behaviorLeap objects.
            %Call the analogous method from behavior
            bcat=vertcat@behavior(b1,b2);
            bcat.trialResponded=vertcat(b1.trialResponded,b2.trialResponded);
        end

        
        function b = findMovementOnset(b,movementProfile)
            
            %Find movement onsets based on piecewise warping of
            %acceleration profiles on each trial. This is based on the
            %piecewise linear warping. Methodology based on Ganguli 2020.
            %Ganguli 2020 warps timeseries such that there is maximal
            %alignment between them. We are interested in when an
            %acceleration increases rapidly. This is the movement onset.
            %Instead, we warp the movement onsets to fit a template
            %consisting of a horizontal line, followed by a line with
            %non-zero slope. The point where these two pieces meet is the
            %movement onsent.
            
            N=size(movementProfile,1);
            T=size(movementProfile,2)+1;
            tnorm=((1:T)'-1)./(T-1);
            
            template=[NaN(1,169),zeros(1,10),0:0.05:1,NaN(1,200)]';
            %Template contains mostly NaNs to prevent wild fits
            
            [alpha,beta,omega,F,Fnewind,Fhistory]=warpSolver(movementProfile,...
                template,repmat([0;0.4525;1],1,N),repmat([0;0.4525;1],1,N),...
                repmat([0;0.4525;1],1,N),repmat([0;0.4525;1],1,N),10,200,0.2);
            omegainv=warpfun(tnorm,beta,alpha);
            Xalign=arrayfun(@(x) interp1(tnorm(1:end-1),movementProfile(x,:),omegainv(:,x)),1:N,'uniformoutput',false);
            Xalign=horzcat(Xalign{:});
            
            omegainv=warpfun(tnorm,beta,alpha);
            b.trialResponded.moveind=b.trialResponded.stimoffind-(201-(1+round(omegainv(181,:)*T)))';
            b.trialResponded.movetime=(b.trialResponded.moveind-1)*0.0091+b.trialResponded.frame1;
            b.trialResponded.movementProfileAligned=Xalign';
            
            if ~isempty(b.tev1_trials)
                responded=b.trial.responded;
                tev1_trials=b.tev1_trials(responded,:);
                timeoffset=tev1_trials(:,6)-b.trial.event_time(responded,4)-b.trial.t(responded,1);
                tev1_move=zeros(size(tev1_trials,1),1);
                tev1_move(~isnan(b.trialResponded.movetime))=b.trialResponded.movetime(~isnan(b.trialResponded.movetime))+timeoffset(~isnan(b.trialResponded.movetime));
                b.tev1_trials=[b.tev1_trials,NaN(size(b.tev1_trials,1),1)];
                b.tev1_trials(responded,end)=tev1_move;
            end
        end
        
        function b = findReachOnset(b,movementProfile)
            %Method analagous to above
            
            N=size(movementProfile,1);
            T=size(movementProfile,2)+1;
            tnorm=((1:T)'-1)./(T-1);
            
            template=[NaN(1,299),zeros(1,10),0:0.05:1,NaN(1,70)]';
            
            [alpha,beta,omega,F,Fnewind,Fhistory]=warpSolver(movementProfile,...
                template,repmat([0;0.4525;1],1,N),repmat([0;0.4525;1],1,N),...
                repmat([0;0.4525;1],1,N),repmat([0;0.4525;1],1,N),10,200,0.2);
            omegainv=warpfun(tnorm,beta,alpha);
            Xalign=arrayfun(@(x) interp1(tnorm(1:end-1),movementProfile(x,:),omegainv(:,x)),1:N,'uniformoutput',false);
            Xalign=horzcat(Xalign{:});
            
            omegainv=warpfun(tnorm,beta,alpha);
            b.trialRespondedReach.moveind=b.trialRespondedReach.targonind-(201-(1+round(omegainv(311,:)*T)))';
            b.trialRespondedReach.movetime=(b.trialRespondedReach.moveind-1)*0.0091+b.trialRespondedReach.frame1;
            b.trialRespondedReach.movementProfileAligned=Xalign';
            
            if ~isempty(b.tev1_trials)
                responded=b.trial.respondedReach;
                tev1_trials=b.tev1_trials(responded,:);
                timeoffset=tev1_trials(:,3)-b.trial.event_time(responded,2)-b.trial.t(responded,1);
                tev1_move=zeros(size(tev1_trials,1),1);
                tev1_move(~isnan(b.trialRespondedReach.movetime))=b.trialRespondedReach.movetime(~isnan(b.trialRespondedReach.movetime))+timeoffset(~isnan(b.trialRespondedReach.movetime));
                b.tev1_trials(responded,end)=tev1_move;
            end
        end
        
        function b = verifyMovementOnset(b,trials)
            %The automated functions above do a good job with regular
            %movement profiles. But our patients have Parkinson's disease,
            %tremor, etc, so sometimes the profiles are more challenging.
            %This method displays each movement profile along with the
            %stimulus onset and offset times and the automatically marked
            %movement onset. Keyboard entry is then used to verify or
            %adjust the movement onsent.
            % y - accept
            % n - reject and pick new point
            % g - go to previous trial
            % f - invalidate trial: trial where movement onset cannot be
            % found or inadvertent fixation break etc
            % s - save (automatic save is at the end of each session)
            % q- quit
            
            if nargin<2
                trials=1:nnz(b.trial.responded);
            end
            trialsFromAll=find(b.trial.responded);
            trialsFromAll=trialsFromAll(trials);
            
            event_time=b.trial.event_time(trialsFromAll,:);
            t=b.trial.t(trialsFromAll);
            touchData=b.trialResponded.touchData(trials);
            vel=b.trialResponded.vel(trials);
            moveind=b.trialResponded.moveind(trials);
            moveindauto=moveind;
            frame1=b.trialResponded.frame1(trials);
            
            endind=min(moveind+200,cellfun(@length,vel));
            startind=max(moveind-200,1);
            
            velmatMove=NaN(length(vel),401);
            
            for i=1:length(vel)
                velmatMove(i,(startind(i)-moveind(i)+201):(endind(i)-moveind(i)+201))=vel{i}(startind(i):endind(i));
            end
            
            stimoffind=arrayfun(@(x,y) discretize(x,0:9.1:y{1}(end,8)),(event_time(:,4)-(frame1-t(:,1)))*1000,touchData);
            stimonind=arrayfun(@(x,y) discretize(x,0:9.1:y{1}(end,8)),(event_time(:,3)-(frame1-t(:,1)))*1000,touchData);
            
            movshift=zeros(size(velmatMove,1),1);
            
            stopLoop=false;
            i=1;
            while i<=length(vel) && ~stopLoop
                ax1=subplot(1,1,1);
                plot(velmatMove(i,:),'linewidth',2);
                hold on
                movplot=plot(201,velmatMove(i,201),'o','markersize',10,'linewidth',2);
                stimoffplot=plot(201+stimoffind(i)-moveindauto(i),velmatMove(i,201+stimoffind(i)-moveindauto(i)),'o','markersize',10,'linewidth',2);
                stimonplot=plot(max(201+stimonind(i)-moveindauto(i),1),velmatMove(i,max(201+stimonind(i)-moveindauto(i),1)),'o','markersize',10,'linewidth',2);
                if movshift(i)>0
                    movshiftplot=plot(movshift(i),velmatMove(i,movshift(i)),'marker','o','markersize',10,'linewidth',2);
                    legend([movplot,stimonplot,stimoffplot,movshiftplot],'Move onset (auto)','Stim on','Stim off','Move onset (manual)');
                elseif isnan(moveind(i))
                    legend([movplot,stimonplot,stimoffplot],'Move Onset (auto)','Stim on','Stim off');
                    text(0.1,0.1,'No movement onset','units','normalized');
                else
                   legend([movplot,stimonplot,stimoffplot],'Move Onset (auto)','Stim on','Stim off'); 
                end
                title(['Sub ',num2str(b.metadata.s),' Block ',num2str(b.metadata.blocknum),' Trial ',num2str(i),'/',num2str(length(vel))]);
                
                prompt=true;
                while prompt==true
                    k=waitforbuttonpress;
                    if k==1
                        str=get(gcf,'CurrentCharacter');
                        if strcmp(str,'y')
                            prompt=false;
                            i=i+1;
                        elseif strcmp(str,'n')
                            [x,y]=ginput(1);
                            xdiff=bsxfun(@minus,x,1:401);
                            [~,movshift(i)]=min(abs(xdiff));
                            moveind(i)=moveindauto(i)+movshift(i)-201;
                            subplot(1,1,1)
                            plot(movshift(i),velmatMove(i,movshift(i)),'o','markersize',10,'linewidth',2);
                        elseif strcmp(str,'f')
                            prompt=false;
                            moveind(i)=NaN;
                            i=i+1;
                        elseif strcmp(str,'g')
                            prompt=false;
                            i=i-1;
                        elseif strcmp(str,'q')
                            prompt=false;
                            stopLoop=true;
                        elseif strcmp(str,'s')
                            b.trialResponded.moveind=moveind;
                            b.trialResponded.moveshift=movshift;
                        else
                            continue
                        end
                    else
                        continue
                    end
                end
                cla(ax1)
            end
            b.trialResponded.moveind(trials)=moveind;
            b.trialResponded.moveshift(trials)=movshift;
            
            movetime=(moveind-1)*0.0091+frame1;
            b.trialResponded.movetime(trials)=movetime;
            
            tev1_trials=b.tev1_trials(trialsFromAll,:);
            timeoffset=tev1_trials(:,6)-event_time(:,4)-t(:,1);
            tev1_move=zeros(size(tev1_trials,1),1);
            tev1_move(~isnan(movetime))=movetime(~isnan(movetime))+timeoffset(~isnan(movetime));
            b.tev1_trials(:,10)=NaN;
            b.tev1_trials(b.trial.responded,10)=tev1_move;
        end
        
        function b = verifyReachOnset(b,trials)
            %Same as above
            
            if nargin<2
                trials=1:nnz(b.trial.respondedReach);
            end
            trialsFromAll=find(b.trial.respondedReach);
            trialsFromAll=trialsFromAll(trials);
            
            event_time=b.trial.event_time(trialsFromAll,:);
            t=b.trial.t(trialsFromAll);
            touchData=b.trialRespondedReach.touchData(trials);
            vel=b.trialRespondedReach.vel(trials);
            moveind=b.trialRespondedReach.moveind(trials);
            moveindauto=moveind;
            frame1=b.trialRespondedReach.frame1(trials);
            
            endind=min(moveind+200,cellfun(@length,vel));
            startind=max(moveind-200,1);
            
            velmatMove=NaN(length(vel),401);
            
            for i=1:length(vel)
                velmatMove(i,(startind(i)-moveind(i)+201):(endind(i)-moveind(i)+201))=vel{i}(startind(i):endind(i));
            end
            
            targonind=arrayfun(@(x,y) discretize(x,0:9.1:y{1}(end,8)),(event_time(:,2)-(frame1-t(:,1)))*1000,touchData);         
            
            movshift=zeros(size(velmatMove,1),1);
            
            stopLoop=false;
            i=1;
            while i<=length(vel) && ~stopLoop
                ax1=subplot(1,1,1);
                plot(velmatMove(i,:),'linewidth',2);
                hold on
                movplot=plot(201,velmatMove(i,201),'o','markersize',10,'linewidth',2);
                targonplot=plot(max(201+targonind(i)-moveindauto(i),1),velmatMove(i,max(201+targonind(i)-moveindauto(i),1)),'o','markersize',10,'linewidth',2);
                if movshift(i)>0
                    movshiftplot=plot(movshift(i),velmatMove(i,movshift(i)),'marker','o','markersize',10,'linewidth',2);
                    legend([movplot,targonplot,movshiftplot],'Move onset (auto)','Targ on','Move onset (manual)');
                elseif isnan(moveind(i))
                    legend([movplot,targonplot],'Move Onset (auto)','Targ on');
                    text(0.1,0.1,'No movement onset','units','normalized');
                else
                   legend([movplot,targonplot],'Move Onset (auto)','Targ on'); 
                end
                title(['Sub ',num2str(b.metadata.s),' Block ',num2str(b.metadata.blocknum),' Trial ',num2str(i),'/',num2str(length(vel))]);
                
                prompt=true;
                while prompt==true
                    k=waitforbuttonpress;
                    if k==1
                        str=get(gcf,'CurrentCharacter');
                        if strcmp(str,'y')
                            prompt=false;
                            i=i+1;
                        elseif strcmp(str,'n')
                            [x,y]=ginput(1);
                            xdiff=bsxfun(@minus,x,1:401);
                            [~,movshift(i)]=min(abs(xdiff));
                            moveind(i)=moveindauto(i)+movshift(i)-201;
                            subplot(1,1,1)
                            plot(movshift(i),velmatMove(i,movshift(i)),'o','markersize',10,'linewidth',2);
                        elseif strcmp(str,'f')
                            prompt=false;
                            moveind(i)=NaN;
                            i=i+1;
                        elseif strcmp(str,'g')
                            prompt=false;
                            i=i-1;
                        elseif strcmp(str,'q')
                            prompt=false;
                            stopLoop=true;
                        elseif strcmp(str,'s')
                            b.trialResponded.moveind=moveind;
                            b.trialResponded.moveshift=movshift;
                        else
                            continue
                        end
                    else
                        continue
                    end
                end
                cla(ax1)
            end
            b.trialRespondedReach.moveind(trials)=moveind;
            b.trialRespondedReach.moveshift(trials)=movshift;
            
            movetime=(moveind-1)*0.0091+frame1;
            b.trialResponded.movetime(trials)=movetime;
            
            tev1_trials=b.tev1_trials(trialsFromAll,:);
            timeoffset=tev1_trials(:,3)-event_time(:,2)-t(:,1);
            tev1_move=zeros(size(tev1_trials,1),1);
            tev1_move(~isnan(movetime))=movetime(~isnan(movetime))+timeoffset(~isnan(movetime));
            b.tev1_trials(b.trial.respondedReach,10)=tev1_move;
        end
        
        
        function b = alignKinematics(b,interp_times,eventOrd,lag)
            
            %Align kinematics to events.
            %Inputs:
            % 
            % interp_times
            %   Vector of length T consisting of the times
            %   relative to each event to align the kinematics. For examples
            %   -4:0.01:4 will align 4 seconds of data before and 4 seconds
            %   of data after each event at bins of 0.01 second.
            % eventOrd
            %   Vector of events to align to. These events correspond to
            %   the columns of tev1_trials.
            % lag (optional)
            %   Vector of offsets to the alignment. This will align the events
            %   to the event + lag.
            %
            %
            % This method operates on hand position data in touchData and
            % interpolates data to the bins specified. Results are stored
            % in b.trialResponded.velAlign, accAlign, velAlign2d,
            % accAlign2d.
            %
            % velAlign is a N x J x T x 4 x L array of velocities for N
            % trials, J events, T times, [x,y,z,total] velocities, and L
            % lags. 2d matrices are [x,y,total] for the 4th dimension.
            
            % Extract data from behavior object.
            responded=b.trial.responded;
            frame1=b.trialResponded.frame1;
            t=b.trial.t(responded);
            touchData=b.trialResponded.touchData;
            if nargin<4
                lag=0;
            end
            
            % Convert AO times to rome time since kinematics are in rome
            % time.
            timeoffset=b.tev1_trials(responded,6)-b.trial.event_time(responded,4);
            event_time=b.tev1_trials(responded,eventOrd)-timeoffset+permute(lag,[1,3,2]);
            %Event time is adjusted using lag.
            
            %Convert rome time to tome relative to the first frame of
            %position data
            event_time_leap=event_time-(frame1-t(:,1));
            nEvents=size(event_time,2);
            nlags=length(lag);
            
            % Pre-allocate
            vel=NaN(nEvents,length(interp_times)-1,4,nlags,size(touchData,1));
            acc=NaN(nEvents,length(interp_times)-2,4,nlags,size(touchData,1));
            
            vel2d=NaN(nEvents,length(interp_times)-1,3,nlags,size(touchData,1));
            acc2d=NaN(nEvents,length(interp_times)-2,3,nlags,size(touchData,1));
            
            % Define the smoothing kernel. Simple gaussian kernel.
            wind=normpdf(0:50,0,20)';
            wind=wind/sum(wind);
            %We will convolve the position using this kernel. Since we are
            %doing this many times, it is faster to generate a convolution
            %matrix for later use.
            c=convmtx(wind,length(interp_times)-1);
            c=sparse(c);
            
            cacc=c(1:end-1,1:end-1); %convultion matrix for accleration (one bin smaller)

            for i=1:size(touchData,1)
                if any(isnan(event_time_leap(i,:)))
                    continue
                end
                touchInterp=NaN(length(interp_times),3,nEvents,nlags);
                touchInterp2d=NaN(length(interp_times),2,nEvents,nlags);
                alignedTS=touchData{i}(:,8)/1000-event_time_leap(i,1); %convert Leap times to relative to first event
                for z=1:3
                    % We will use linear interpolation to do two things:
                    % 1. make the time bins equal, since the frame are not
                    % collected with a perfectly constant frame rate
                    % 2. offset the frames as needed based on the lag.
                    % Since we are doing lots of interpolation using the
                    % same baseline data, it is faster to use the
                    % griddedInterpolant class.
                    F=griddedInterpolant(alignedTS,touchData{i}(:,z+2),'linear','none');
                    for j=1:nEvents
                        for k=1:nlags
                            %Times to inerpolate to
                            new_times=interp_times+event_time_leap(i,j,k)-event_time_leap(i,1,1);
                            touchInterp(:,z,j,k)=F(new_times); %do the interpolation
                        end
                    end
                end
                for z=1:2
                    F=griddedInterpolant(alignedTS,touchData{i}(:,z),'linear','none');
                    for j=1:nEvents
                        for k=1:nlags
                            new_times=interp_times+event_time_leap(i,j,k)-event_time_leap(i,1,1);
                            touchInterp2d(:,z,j)=F(new_times);
                        end
                    end
                end
                
                %Calculate speed and acceleration from the aligned, interpolated position data
                
                velraw=diff(touchInterp)./0.01;
                velraw(:,4,:,:)=sqrt(sum(velraw.^2,2));
                vel(:,:,:,:,i)=permute(velraw,[3,1,2,4]);

                
                velraw=diff(touchInterp2d)./0.01;
                velraw(:,3,:,:)=sqrt(sum(velraw.^2,2));

                vel2d(:,:,:,:,i)=permute(velraw,[3,1,2,4]);
                
                accraw=diff(touchInterp,2)./1e-4;
                accraw(:,4,:,:)=sqrt(sum(accraw.^2,2));
                acc(:,:,:,:,i)=permute(accraw,[3,1,2,4]);
                
                accraw=diff(touchInterp2d,2)./1e-4;
                accraw(:,3,:,:)=sqrt(sum(accraw.^2,2));
                acc2d(:,:,:,:,i)=permute(accraw,[3,1,2,4]);
                
                
            end
            % Permute dimensions to the form of our output
            vel=permute(vel,[2,5,1,3,4]);
            vel2d=permute(vel2d,[2,5,1,3,4]);
            acc=permute(acc,[2,5,1,3,4]);
            acc2d=permute(acc2d,[2,5,1,3,4]);
            
            % Next we do smooth the data by multiplying our convulution
            % matrix. To prevent edge effects caused by incomplete data at
            % the edges, smooth a surrogate data set consisting of ones and
            % zeros representing present and absent data and use this as a
            % denominator.
            
            nanLog=isnan(vel(:,:,:,1,:));
            mask=ones(length(interp_times)-1,size(touchData,1),nEvents,1,nlags);
            mask(nanLog)=0;
            mask=reshape(mask,length(interp_times)-1,size(touchData,1)*nEvents*nlags);
            normfactor=c*mask;
            normfactor=permute(reshape(normfactor(1:end-49,:),size(normfactor,1)-49,size(touchData,1),nEvents,nlags),[2,3,1,5,4]);
            
            vel(repmat(nanLog,1,1,1,4))=0;
            vel=reshape(vel,length(interp_times)-1,size(touchData,1)*nEvents*4*nlags);
            vel=(c*vel);
            vel(end-49,:)=NaN;
            vel=permute(reshape(vel(1:end-49,:),length(interp_times),size(touchData,1),nEvents,4,nlags),[2,3,1,4,5]);
            vel=vel./normfactor;
            
            vel2d(repmat(nanLog,1,1,1,3))=0;
            vel2d=reshape(vel2d,length(interp_times)-1,size(touchData,1)*nEvents*3*nlags);
            vel2d=c*vel2d;
            vel2d(end-49,:)=NaN;
            vel2d=permute(reshape(vel2d(1:end-49,:),length(interp_times),size(touchData,1),nEvents,3,nlags),[2,3,1,4,5]);
            vel2d=vel2d./normfactor;
            
            acc(repmat(nanLog(1:end-1,:,:,:,:),1,1,1,4))=0;
            acc=reshape(acc,length(interp_times)-2,size(touchData,1)*nEvents*4*nlags);
            acc=(cacc*acc);
            acc((end-49):(end-48),:)=NaN;
            acc=permute(reshape(acc(1:end-48,:),length(interp_times),size(touchData,1),nEvents,4,nlags),[2,3,1,4,5]);
            acc=acc./normfactor;
            
            acc2d(repmat(nanLog(1:end-1,:,:,:,:),1,1,1,3))=0;
            acc2d=reshape(acc2d,length(interp_times)-2,size(touchData,1)*nEvents*3*nlags);
            acc2d=(cacc*acc2d);
            acc2d((end-49):(end-48),:)=NaN;
            acc2d=permute(reshape(acc2d(1:end-48,:),length(interp_times),size(touchData,1),nEvents,3,nlags),[2,3,1,4,5]);
            acc2d=acc2d./normfactor;
            
            b.trialResponded.velAlign=vel;
            b.trialResponded.accAlign=acc;
            b.trialResponded.velAlign2d=vel2d;
            b.trialResponded.accAlign2d=acc2d;
            
            if ~isempty(b.trialRespondedReach)
                
                responded=b.trial.respondedReach;
                frame1=b.trialRespondedReach.frame1;
                t=b.trial.t(responded);
                touchData=b.trialRespondedReach.touchData;
                if nargin<4
                    lag=0;
                end
                
                % Convert AO times to rome time since kinematics are in rome
                % time.
                timeoffset=b.tev1_trials(responded,3)-b.trial.event_time(responded,2);
                event_time=b.tev1_trials(responded,eventOrd)-timeoffset+permute(lag,[1,3,2]);
                %Event time is adjusted using lag.
                
                %Convert rome time to tome relative to the first frame of
                %position data
                event_time_leap=event_time-(frame1-t(:,1));
                nEvents=size(event_time,2);
                nlags=length(lag);
                
                % Pre-allocate
                vel=NaN(nEvents,length(interp_times)-1,4,nlags,size(touchData,1));
                acc=NaN(nEvents,length(interp_times)-2,4,nlags,size(touchData,1));
                
                vel2d=NaN(nEvents,length(interp_times)-1,3,nlags,size(touchData,1));
                acc2d=NaN(nEvents,length(interp_times)-2,3,nlags,size(touchData,1));
                
                % Define the smoothing kernel. Simple gaussian kernel.
                wind=normpdf(0:50,0,20)';
                wind=wind/sum(wind);
                %We will convolve the position using this kernel. Since we are
                %doing this many times, it is faster to generate a convolution
                %matrix for later use.
                c=convmtx(wind,length(interp_times)-1);
                c=sparse(c);
                
                cacc=c(1:end-1,1:end-1); %convultion matrix for accleration (one bin smaller)
                
                for i=1:size(touchData,1)
                    if any(isnan(event_time_leap(i,:)))
                        continue
                    end
                    touchInterp=NaN(length(interp_times),3,nEvents,nlags);
                    touchInterp2d=NaN(length(interp_times),2,nEvents,nlags);
                    alignedTS=touchData{i}(:,8)/1000-event_time_leap(i,1); %convert Leap times to relative to first event
                    for z=1:3
                        % We will use linear interpolation to do two things:
                        % 1. make the time bins equal, since the frame are not
                        % collected with a perfectly constant frame rate
                        % 2. offset the frames as needed based on the lag.
                        % Since we are doing lots of interpolation using the
                        % same baseline data, it is faster to use the
                        % griddedInterpolant class.
                        F=griddedInterpolant(alignedTS,touchData{i}(:,z+2),'linear','none');
                        for j=1:nEvents
                            for k=1:nlags
                                %Times to inerpolate to
                                new_times=interp_times+event_time_leap(i,j,k)-event_time_leap(i,1,1);
                                touchInterp(:,z,j,k)=F(new_times); %do the interpolation
                            end
                        end
                    end
                    for z=1:2
                        F=griddedInterpolant(alignedTS,touchData{i}(:,z),'linear','none');
                        for j=1:nEvents
                            for k=1:nlags
                                new_times=interp_times+event_time_leap(i,j,k)-event_time_leap(i,1,1);
                                touchInterp2d(:,z,j)=F(new_times);
                            end
                        end
                    end
                    
                    %Calculate speed and acceleration from the aligned, interpolated position data
                    
                    velraw=diff(touchInterp)./0.01;
                    velraw(:,4,:,:)=sqrt(sum(velraw.^2,2));
                    vel(:,:,:,:,i)=permute(velraw,[3,1,2,4]);
                    
                    
                    velraw=diff(touchInterp2d)./0.01;
                    velraw(:,3,:,:)=sqrt(sum(velraw.^2,2));
                    
                    vel2d(:,:,:,:,i)=permute(velraw,[3,1,2,4]);
                    
                    accraw=diff(touchInterp,2)./1e-4;
                    accraw(:,4,:,:)=sqrt(sum(accraw.^2,2));
                    acc(:,:,:,:,i)=permute(accraw,[3,1,2,4]);
                    
                    accraw=diff(touchInterp2d,2)./1e-4;
                    accraw(:,3,:,:)=sqrt(sum(accraw.^2,2));
                    acc2d(:,:,:,:,i)=permute(accraw,[3,1,2,4]);
                    
                    
                end
                % Permute dimensions to the form of our output
                vel=permute(vel,[2,5,1,3,4]);
                vel2d=permute(vel2d,[2,5,1,3,4]);
                acc=permute(acc,[2,5,1,3,4]);
                acc2d=permute(acc2d,[2,5,1,3,4]);
                
                % Next we do smooth the data by multiplying our convulution
                % matrix. To prevent edge effects caused by incomplete data at
                % the edges, smooth a surrogate data set consisting of ones and
                % zeros representing present and absent data and use this as a
                % denominator.
                
                nanLog=isnan(vel(:,:,:,1,:));
                mask=ones(length(interp_times)-1,size(touchData,1),nEvents,1,nlags);
                mask(nanLog)=0;
                mask=reshape(mask,length(interp_times)-1,size(touchData,1)*nEvents*nlags);
                normfactor=c*mask;
                normfactor=permute(reshape(normfactor(1:end-49,:),size(normfactor,1)-49,size(touchData,1),nEvents,nlags),[2,3,1,5,4]);
                
                vel(repmat(nanLog,1,1,1,4))=0;
                vel=reshape(vel,length(interp_times)-1,size(touchData,1)*nEvents*4*nlags);
                vel=(c*vel);
                vel(end-49,:)=NaN;
                vel=permute(reshape(vel(1:end-49,:),length(interp_times),size(touchData,1),nEvents,4,nlags),[2,3,1,4,5]);
                vel=vel./normfactor;
                
                vel2d(repmat(nanLog,1,1,1,3))=0;
                vel2d=reshape(vel2d,length(interp_times)-1,size(touchData,1)*nEvents*3*nlags);
                vel2d=c*vel2d;
                vel2d(end-49,:)=NaN;
                vel2d=permute(reshape(vel2d(1:end-49,:),length(interp_times),size(touchData,1),nEvents,3,nlags),[2,3,1,4,5]);
                vel2d=vel2d./normfactor;
                
                acc(repmat(nanLog(1:end-1,:,:,:,:),1,1,1,4))=0;
                acc=reshape(acc,length(interp_times)-2,size(touchData,1)*nEvents*4*nlags);
                acc=(cacc*acc);
                acc((end-49):(end-48),:)=NaN;
                acc=permute(reshape(acc(1:end-48,:),length(interp_times),size(touchData,1),nEvents,4,nlags),[2,3,1,4,5]);
                acc=acc./normfactor;
                
                acc2d(repmat(nanLog(1:end-1,:,:,:,:),1,1,1,3))=0;
                acc2d=reshape(acc2d,length(interp_times)-2,size(touchData,1)*nEvents*3*nlags);
                acc2d=(cacc*acc2d);
                acc2d((end-49):(end-48),:)=NaN;
                acc2d=permute(reshape(acc2d(1:end-48,:),length(interp_times),size(touchData,1),nEvents,3,nlags),[2,3,1,4,5]);
                acc2d=acc2d./normfactor;
                
                b.trialRespondedReach.velAlign=vel;
                b.trialRespondedReach.accAlign=acc;
                b.trialRespondedReach.velAlign2d=vel2d;
                b.trialRespondedReach.accAlign2d=acc2d;
            
            end
            
        end
        
        
        function [veltrial,acctrial,veltrial2d,acctrial2d]=extractKinematics(b,preinds,postinds,type,types,kintype)
            
            
            % Extract kinematics across multiple blocks. This method is
            % meant to operate across multiple blocks via a call such as
            % b(1:5).extractKinematics(...). This would extract kinematics
            % for blocks 1:5.
            %
            % Inputs:
            %
            % preinds, postinds
            %   vectors specifying the start and end bins of the data to
            %   extract. These correspond to the 3rd dimension of
            %   trialResponded.velAlign and to interp_times supplied in the
            %   alignKinematics method. Each vector must be of length equal
            %   to the number of aligned events (the 2nd dimension of
            %   velAlign and the length of eventOrd in alignKinematifcs
            %   above).
            %
            % type
            %   1xM cell array where M is the number of blocks the method
            %   is called on. Each cell contains a 1xN vector of numeric trial
            %   types with N equal to the length of tev1_trials.
            %
            % types
            %   Vector of valid trial types. This method will extract
            %   kinematics separately for each trial type.
            %
            % kintype (optional)
            %   '2d' or '3d'. Option flag to extract 2d or 3d kinematics or
            %   both.
            %
            %
            % Outputs:
            %
            % veltrial, acctrial
            %   MxKxTx4 array of aligned velocities/accelerations for the M
            %   blocks, K events, and T times. The last dimension
            %   corresponds to the x,y, and z coordinates and the total
            %   speed/acceleration.
            %
            % veltrial2d, acctrial2d
            %   MxKxTx3 array fo aligned screen velocities/accelerations
            %   arranged as above. The last dimension corresponds to the x
            %   and y coordinates and thetotal speed/acceleration.
            
            
                        
            ntypes=length(types); %trial types
            nevents=length(preinds); % number of events
                                   
            cuminds=[0,cumsum(postinds-preinds+1)]; %boundaries of times for concatenated events
            
            trialnum=arrayfun(@(y) arrayfun(@(x) nnz(intersect(find(type{y}==types(x)),b(y).metrics.trials)),1:ntypes),...
                1:length(b),'uniformoutput',false);
            trialnum=vertcat(trialnum{:}); %number of trials of each type for each subject
            
            nlags=size(b(1).trialResponded.velAlign,5);
            
            if nargin<6
                kintype='';
            end
            
            %pre-allocate
            if ~strcmp(kintype,'2d')
                veltrial=NaN(length(b),ntypes,max(trialnum(:)),cuminds(end),4,nlags);
                acctrial=NaN(length(b),ntypes,max(trialnum(:)),cuminds(end),4,nlags);
            else
                veltrial=[];
                acctrial=[];
            end
            
            if ~strcmp(kintype,'3d')
                veltrial2d=NaN(length(b),ntypes,max(trialnum(:)),cuminds(end),3,nlags);
                acctrial2d=NaN(length(b),ntypes,max(trialnum(:)),cuminds(end),3,nlags);
            else
                veltrial2d=[];
                acctrial2d=[];
            end
            
            for i=1:length(b)
                responded=b(i).trial.responded;
                trialsToSelect=ismember(find(responded),b(i).metrics.trials);
                trials2=find(trialsToSelect); %these are the trial indices in the Align matrices
                
                %these are the trial indices in the type vectors
                if any(strcmp('respondedReach',b(i).trial.Properties.VariableNames))
                    trials=setdiff(b(i).metrics.trials,find(b(i).trial.respondedReach));
                else
                    trials=b(i).metrics.trials;
                end

                % Now we will collect the indices of the kinematics in the
                % Align matrices and the indices that we are assigning them
                % to in the output matrices. We collect the indices upfront
                % in a loop and do the assignment later in one step. This
                % is much faster.
                for k=1:ntypes
                    if ~strcmp(kintype,'2d')
                        % To generate each index, first generate the
                        % subscripts. Then use sub2ind to get the indices.
                        % The idea behind generating each subscript is to
                        % determine the subscripts for each dimensoin and
                        % then use repmat to expand this vector to the size
                        % of the Aligh matrix.

                        % Start with the time subscript (dimension 3)
                        % Time subscripts expanded by dimensions 4 and 5.
                        % (This can be moved out of the loop but is so fast
                        % I haven't bothered).
                        inds=arrayfun(@(x) repmat(permute(preinds(x):postinds(x),[3,1,2]),1,1,1,4,nlags),1:nevents,'UniformOutput',false);
                        inds=cat(3,inds{:});
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==k)); % Expand by number of trials (dimension 1)
                        subs{3}=inds; % save the subscripts
                        
                        %Subscript 2. This is just k.
                        inds=arrayfun(@(x) reshape(repelem(x,(postinds(x)-preinds(x)+1)*4*nlags*nnz(type{i}(trials)==k)),nnz(type{i}(trials)==k),(postinds(x)-preinds(x)+1),4,nlags),1:nevents,'UniformOutput',false);
                        inds=cat(2,inds{:});
                        subs{2}=inds(:);
                        
                        %Subscript 4. Loop through the index of the
                        %different vectors we are collecting.
                        inds=repmat(permute(1:4,[3,4,1,2]),1,1,cuminds(end),1,nlags);
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==k));
                        subs{4}=inds;
                        
                        %Subscript 5
                        inds=repmat(permute(1:nlags,[3,4,5,1,2]),1,1,cuminds(end),4,1);
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==k));
                        subs{5}=inds;
                        inds=repmat(trials2(type{i}(trials)==k),1,1,cuminds(end),4,nlags);
                        inds=inds(:);
                        subs{1}=inds;
                        
                        % Now we have to make the output subscripts.
                        % Subscripts 1 and 2 are just i and k.
                        subsnew{1}=repelem(i,length(subs{1}))';
                        subsnew{2}=repelem(k,length(subs{1}))';
                        
                        % Subsctipts 3 and 4 loop through the trial and
                        % time indices, respectively.
                        inds=repmat(1:nnz(type{i}(trials)==k),1,1,cuminds(end),4,nlags);
                        inds=inds(:);
                        subsnew{3}=inds;
                        inds=repmat(1:cuminds(end),nnz(type{i}(trials)==k),1,4,nlags);
                        subsnew{4}=inds(:);
                        
                        % The remaining subscript in the output are the same
                        % as the input.
                        
                        % Convert to indices and save for later.
                        indscell{k}=sub2ind(size(b(i).trialResponded.velAlign),subs{:});
                        indsnewcell{k,i}=sub2ind(size(veltrial),subsnew{:},subs{4:5});
                    end
                    if ~strcmp(kintype,'3d')
                        inds=arrayfun(@(x) repmat(permute(preinds(x):postinds(x),[3,1,2]),1,1,1,3,nlags),1:nevents,'UniformOutput',false);
                        inds=cat(3,inds{:});
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==k));
                        subs{3}=inds;
                        inds=arrayfun(@(x) reshape(repelem(x,(postinds(x)-preinds(x)+1)*3*nlags*nnz(type{i}(trials)==k)),nnz(type{i}(trials)==k),(postinds(x)-preinds(x)+1),3,nlags),1:nevents,'UniformOutput',false);
                        inds=cat(2,inds{:});
                        subs{2}=inds(:);
                        inds=repmat(permute(1:3,[3,4,1,2]),1,1,cuminds(end),1,nlags);
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==k));
                        subs{4}=inds;
                        inds=repmat(permute(1:nlags,[3,4,5,1,2]),1,1,cuminds(end),3,1);
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==k));
                        subs{5}=inds;
                        trials2=find(trialsToSelect);
                        inds=repmat(trials2(type{i}(trials)==k),1,1,cuminds(end),3,nlags);
                        inds=inds(:);
                        subs{1}=inds;
                        
                        subsnew{1}=repelem(i,length(subs{1}))';
                        subsnew{2}=repelem(k,length(subs{1}))';
                        inds=repmat(1:nnz(type{i}(trials)==k),1,1,cuminds(end),3,nlags);
                        inds=inds(:);
                        subsnew{3}=inds;
                        inds=repmat(1:cuminds(end),nnz(type{i}(trials)==k),1,3,nlags);
                        subsnew{4}=inds(:);
                        
                        indscell2{k}=sub2ind(size(b(i).trialResponded.velAlign2d),subs{:});
                        indsnewcell2{k,i}=sub2ind(size(veltrial2d),subsnew{:},subs{4:5});
                    end
                end
                % Now we extract the values that will be assigned to the
                % output. 
                if ~strcmp(kintype,'2d')
                    inds=vertcat(indscell{:}); % Make a giant index vector
                    velcell{i}=b(i).trialResponded.velAlign(inds); % Extract all values at once
                    acccell{i}=b(i).trialResponded.accAlign(inds);
                end
                
                if ~strcmp(kintype,'3d')
                    inds=vertcat(indscell2{:});
                    velcell2d{i}=b(i).trialResponded.velAlign2d(inds);
                    acccell2d{i}=b(i).trialResponded.accAlign2d(inds);
                end
            end
            if ~strcmp(kintype,'2d')
                indsnew=vertcat(indsnewcell{:}); % Make a giant index vector for the output.
                veltrial(indsnew)=vertcat(velcell{:}); % Assign all values at once.
                acctrial(indsnew)=vertcat(acccell{:});
                
                veltrial=permute(veltrial,[1,2,4,5,6,3]);
                acctrial=permute(acctrial,[1,2,4,5,6,3]);
            end
            
            if ~strcmp(kintype,'3d')
                indsnew=vertcat(indsnewcell2{:});
                veltrial2d(indsnew)=vertcat(velcell2d{:});
                acctrial2d(indsnew)=vertcat(acccell2d{:});
                veltrial2d=permute(veltrial2d,[1,2,4,5,6,3]);
                acctrial2d=permute(acctrial2d,[1,2,4,5,6,3]);
            end
            
        end
        
        function [veltrial,acctrial,veltrial2d,acctrial2d]=extractKinematicsReach(b,preinds,postinds,type,types,kintype,firstValidBlock)
            
            
            % Extract kinematics across multiple blocks. This method is
            % meant to operate across multiple blocks via a call such as
            % b(1:5).extractKinematics(...). This would extract kinematics
            % for blocks 1:5.
            %
            % Inputs:
            %
            % preinds, postinds
            %   vectors specifying the start and end bins of the data to
            %   extract. These correspond to the 3rd dimension of
            %   trialResponded.velAlign and to interp_times supplied in the
            %   alignKinematics method. Each vector must be of length equal
            %   to the number of aligned events (the 2nd dimension of
            %   velAlign and the length of eventOrd in alignKinematifcs
            %   above).
            %
            % type
            %   1xM cell array where M is the number of blocks the method
            %   is called on. Each cell contains a 1xN vector of numeric trial
            %   types with N equal to the length of tev1_trials.
            %
            % types
            %   Vector of valid trial types. This method will extract
            %   kinematics separately for each trial type.
            %
            % kintype (optional)
            %   '2d' or '3d'. Option flag to extract 2d or 3d kinematics or
            %   both.
            %
            %
            % Outputs:
            %
            % veltrial, acctrial
            %   MxKxTx4 array of aligned velocities/accelerations for the M
            %   blocks, K events, and T times. The last dimension
            %   corresponds to the x,y, and z coordinates and the total
            %   speed/acceleration.
            %
            % veltrial2d, acctrial2d
            %   MxKxTx3 array fo aligned screen velocities/accelerations
            %   arranged as above. The last dimension corresponds to the x
            %   and y coordinates and thetotal speed/acceleration.
            
            
                        
            ntypes=length(types); %trial types
            nevents=length(preinds); % number of events
                                   
            cuminds=[0,cumsum(postinds-preinds+1)]; %boundaries of times for concatenated events
            
            trialnum=arrayfun(@(y) arrayfun(@(x) nnz(intersect(find(type{y}==types(x)),b(y).metrics.trials)),1:ntypes),...
                1:length(b),'uniformoutput',false);
            trialnum=vertcat(trialnum{:}); %number of trials of each type for each subject
            
            nlags=size(b(firstValidBlock).trialRespondedReach.velAlign,5);
            
            if nargin<6
                kintype='';
            end
            
            %pre-allocate
            if ~strcmp(kintype,'2d')
                veltrial=NaN(length(b),ntypes,max(trialnum(:)),cuminds(end),4,nlags);
                acctrial=NaN(length(b),ntypes,max(trialnum(:)),cuminds(end),4,nlags);
            else
                veltrial=[];
                acctrial=[];
            end
            
            if ~strcmp(kintype,'3d')
                veltrial2d=NaN(length(b),ntypes,max(trialnum(:)),cuminds(end),3,nlags);
                acctrial2d=NaN(length(b),ntypes,max(trialnum(:)),cuminds(end),3,nlags);
            else
                veltrial2d=[];
                acctrial2d=[];
            end
            
            for i=1:length(b)
                if ~isempty(b(i).trialRespondedReach)
                responded=b(i).trial.respondedReach;
                trialsToSelect=ismember(find(responded),b(i).metrics.trials);
                trials2=find(trialsToSelect); %these are the trial indices in the Align matrices
                
                %these are the trial indices in the type vectors
                trials=setdiff(b(i).metrics.trials,find(b(i).trial.responded));

                % Now we will collect the indices of the kinematics in the
                % Align matrices and the indices that we are assigning them
                % to in the output matrices. We collect the indices upfront
                % in a loop and do the assignment later in one step. This
                % is much faster.
                for k=1:ntypes
                    if ~strcmp(kintype,'2d')
                        % To generate each index, first generate the
                        % subscripts. Then use sub2ind to get the indices.
                        % The idea behind generating each subscript is to
                        % determine the subscripts for each dimensoin and
                        % then use repmat to expand this vector to the size
                        % of the Aligh matrix.

                        % Start with the time subscript (dimension 3)
                        % Time subscripts expanded by dimensions 4 and 5.
                        % (This can be moved out of the loop but is so fast
                        % I haven't bothered).
                        inds=arrayfun(@(x) repmat(permute(preinds(x):postinds(x),[3,1,2]),1,1,1,4,nlags),1:nevents,'UniformOutput',false);
                        inds=cat(3,inds{:});
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==types(k))); % Expand by number of trials (dimension 1)
                        subs{3}=inds; % save the subscripts
                        
                        %Subscript 2. This is just k.
                        inds=arrayfun(@(x) reshape(repelem(x,(postinds(x)-preinds(x)+1)*4*nlags*nnz(type{i}(trials)==types(k))),nnz(type{i}(trials)==types(k)),(postinds(x)-preinds(x)+1),4,nlags),1:nevents,'UniformOutput',false);
                        inds=cat(2,inds{:});
                        subs{2}=inds(:);
                        
                        %Subscript 4. Loop through the index of the
                        %different vectors we are collecting.
                        inds=repmat(permute(1:4,[3,4,1,2]),1,1,cuminds(end),1,nlags);
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==types(k)));
                        subs{4}=inds;
                        
                        %Subscript 5
                        inds=repmat(permute(1:nlags,[3,4,5,1,2]),1,1,cuminds(end),4,1);
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==types(k)));
                        subs{5}=inds;
                        inds=repmat(trials2(type{i}(trials)==types(k)),1,1,cuminds(end),4,nlags);
                        inds=inds(:);
                        subs{1}=inds;
                        
                        % Now we have to make the output subscripts.
                        % Subscripts 1 and 2 are just i and k.
                        subsnew{1}=repelem(i,length(subs{1}))';
                        subsnew{2}=repelem(k,length(subs{1}))';
                        
                        % Subsctipts 3 and 4 loop through the trial and
                        % time indices, respectively.
                        inds=repmat(1:nnz(type{i}(trials)==types(k)),1,1,cuminds(end),4,nlags);
                        inds=inds(:);
                        subsnew{3}=inds;
                        inds=repmat(1:cuminds(end),nnz(type{i}(trials)==types(k)),1,4,nlags);
                        subsnew{4}=inds(:);
                        
                        % The remaining subscript in the output are the same
                        % as the input.
                        
                        % Convert to indices and save for later.
                        indscell{k}=sub2ind(size(b(i).trialRespondedReach.velAlign),subs{:});
                        indsnewcell{k,i}=sub2ind(size(veltrial),subsnew{:},subs{4:5});
                    end
                    if ~strcmp(kintype,'3d')
                        inds=arrayfun(@(x) repmat(permute(preinds(x):postinds(x),[3,1,2]),1,1,1,3,nlags),1:nevents,'UniformOutput',false);
                        inds=cat(3,inds{:});
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==types(k)));
                        subs{3}=inds;
                        inds=arrayfun(@(x) reshape(repelem(x,(postinds(x)-preinds(x)+1)*3*nlags*nnz(type{i}(trials)==types(k))),nnz(type{i}(trials)==types(k)),(postinds(x)-preinds(x)+1),3,nlags),1:nevents,'UniformOutput',false);
                        inds=cat(2,inds{:});
                        subs{2}=inds(:);
                        inds=repmat(permute(1:3,[3,4,1,2]),1,1,cuminds(end),1,nlags);
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==types(k)));
                        subs{4}=inds;
                        inds=repmat(permute(1:nlags,[3,4,5,1,2]),1,1,cuminds(end),3,1);
                        inds=inds(:);
                        inds=repelem(inds,nnz(type{i}(trials)==types(k)));
                        subs{5}=inds;
                        trials2=find(trialsToSelect);
                        inds=repmat(trials2(type{i}(trials)==types(k)),1,1,cuminds(end),3,nlags);
                        inds=inds(:);
                        subs{1}=inds;
                        
                        subsnew{1}=repelem(i,length(subs{1}))';
                        subsnew{2}=repelem(k,length(subs{1}))';
                        inds=repmat(1:nnz(type{i}(trials)==types(k)),1,1,cuminds(end),3,nlags);
                        inds=inds(:);
                        subsnew{3}=inds;
                        inds=repmat(1:cuminds(end),nnz(type{i}(trials)==types(k)),1,3,nlags);
                        subsnew{4}=inds(:);
                        
                        indscell2{k}=sub2ind(size(b(i).trialRespondedReach.velAlign2d),subs{:});
                        indsnewcell2{k,i}=sub2ind(size(veltrial2d),subsnew{:},subs{4:5});
                    end
                end
                % Now we extract the values that will be assigned to the
                % output. 
                if ~strcmp(kintype,'2d')
                    inds=vertcat(indscell{:}); % Make a giant index vector
                    velcell{i}=b(i).trialRespondedReach.velAlign(inds); % Extract all values at once
                    acccell{i}=b(i).trialRespondedReach.accAlign(inds);
                end
                
                if ~strcmp(kintype,'3d')
                    inds=vertcat(indscell2{:});
                    velcell2d{i}=b(i).trialRespondedReach.velAlign2d(inds);
                    acccell2d{i}=b(i).trialRespondedReach.accAlign2d(inds);
                end
                end
            end
            if ~strcmp(kintype,'2d')
                indsnew=vertcat(indsnewcell{:}); % Make a giant index vector for the output.
                veltrial(indsnew)=vertcat(velcell{:}); % Assign all values at once.
                acctrial(indsnew)=vertcat(acccell{:});
                
                veltrial=permute(veltrial,[1,2,4,5,6,3]);
                acctrial=permute(acctrial,[1,2,4,5,6,3]);
            end
            
            if ~strcmp(kintype,'3d')
                indsnew=vertcat(indsnewcell2{:});
                veltrial2d(indsnew)=vertcat(velcell2d{:});
                acctrial2d(indsnew)=vertcat(acccell2d{:});
                veltrial2d=permute(veltrial2d,[1,2,4,5,6,3]);
                acctrial2d=permute(acctrial2d,[1,2,4,5,6,3]);
            end
            
        end
    end
    
end