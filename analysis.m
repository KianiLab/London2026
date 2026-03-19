pathbase = '/Users/Dennis/dots_confidence/derived/data_032026/'; %set to main project folder

%Load preassembled block file
load(fullfile(pathbase,'blocks.mat')); %load preassembled block file
load(fullfile(pathbase,'invalidTrials.mat')); %Use only periods with stable neural recordings
dataPath=[pathbase]; %assemble paths to data
arrayfun(@(x) x.replacePath('<pathbase>/',dataPath),blocks);

%Pull in lead mapping spreadsheet
lead_mapping_table = readtable([dataPath, 'raw/lead_mapping.xlsx']); %Load lead mapping spreadsheet as table
lead_mapping.patient = lead_mapping_table.Patient; %Create struct from relevant fields
lead_mapping.block = lead_mapping_table.Block;
lead_mapping.lead = cell(size(lead_mapping_table, 1), 1);
for table_index = 1:size(lead_mapping_table, 1)
    lead_mapping.lead{table_index} = [lead_mapping_table.PathAO{table_index}, '_', lead_mapping_table.Lead{table_index}];
end
%% Firing rates and PSTHs

%Align spikes to events for each neuron. Results in neuron objects.
events_to_align = [1:4,6:10]; %Events to align spikes to (tev1_events)
spikesortingtable=neuron.importSpikesortingData([pathbase,'raw/dots_confidence_spikesorting_v2.xlsx']);

%Define event names
all_event_names = [blocks(1).tev1_event_names, 'movement_onset'];


for i=1:length(blocks)
    neurons{i}=neuron(blocks(i),[1:4,6:10],spikesortingtable);
end
neurons=horzcat(neurons{:});

%Select valid trials.
trialsToSelect([1:23,37:39])=arrayfun(@(x) find((neurons(2,x).behavior.trial.responded & neurons(2,x).behavior.trial.confidenceTrial)),[1:23,37:39],'uniformoutput',false);

%Select valid trials for blocks with Reach trials
trialsToSelect([24:36,40:64])=arrayfun(@(x) find((neurons(2,x).behavior.trial.responded & neurons(2,x).behavior.trial.confidenceTrial) | neurons(2,x).behavior.trial.respondedReach),[24:36,40:64],'uniformoutput',false);

%Remove invalid trials
for i=[11:14,24:25,37:64]
      trialsToSelect{i}(ismember(trialsToSelect{i},invalidTrials{i}))=[];
end

neurons.standardizeTrials([2,4,10,7,9],trialsToSelect);
neurons.trialCensor([2,4,10,9],[0.5,0.2,0.1,0.1],[0,-0.2,0,0]); %Censor spikes based on previous and subsequent events
neurons.calcFR; %Instantaneous firing rates on each trial

%Remove unstable neurons
goodcells=[1:36,38:64];
neurons=neurons(:,goodcells);
%% Entire spiking activity channels
% Most recordings here use the Alpha Probe which has additional channels
% that cannot be sorted but contain background spiking acitivity. We
% extract firing rate equivalent information from these channels using the
% entire spiking activity metric.
%% Import channel information
leadmapping=readtable([dataPath, 'raw/lead_mapping.xlsx']); %Load lead mapping spreadsheet as table
leadmapping.leadID=cellfun(@(x,y) [x,'_',y],leadmapping.PathAO,leadmapping.Lead,'UniformOutput',false);
leadmapping.Area=string(leadmapping.Area);
esapath=[pathbase,'ESA_100Hz_sig0.2/'];
%% Calculate ESA (takes a while)
% The result is stored in the folder esapath for later use. To use the
% pre-calculated ESA, skip this section.
esapath=[pathbase,'ESA_100Hz_sig0.2/'];
for i=1:length(blocks)
    blocks(i).entireSpikeAct(leadmapping,true,esapath);
end
%%
% Select trials and censor data around previous and subsequent events as
% was done for the spiking data.
trialsToSelectEsa([1:6,11])=arrayfun(@(x) find((blocks(x).trial.responded & blocks(x).trial.confidenceTrial)),[1:6,11],'uniformoutput',false);
trialsToSelectEsa([7,8,9,10,12:16])=arrayfun(@(x) find((blocks(x).trial.responded & blocks(x).trial.confidenceTrial) | blocks(x).trial.respondedReach),[7,8,9,10,12:16],'uniformoutput',false);
for i=1:length(blocks)
    trialsToSelectEsa{i}(any(isnan(blocks(i).tev1_trials(trialsToSelectEsa{i},[2,4,10,9])),2))=[];
end
arrayfun(@(x) blocks(x).trialCensor(trialsToSelectEsa{x},[2,4,10,9],[0.5,0.2,0.1,0.1],[0,-0.2,0,0]),1:length(blocks));
%% Align trials to events
pathalign=[pathbase,'ESAalign_100Hz_sig0.2/'];
esaAlign=arrayfun(@(x) blocks(x).alignESA(esapath,pathalign,[2,4,10,9],[],[]),1:length(blocks),'uniformoutput',false);
%%
% Create some helper variables for later use. difficulty binarizes the
% stimulus strenghs into approximately equal parts: hard (1) and easy (2). 
for j=1:length(neurons)
    if ismember(j,[24:30,31:36,39:length(neurons)])
        reachTrials{j}=neurons(2,j).behavior.trial.respondedReach;
    else
        reachTrials{j}=false(size(neurons(2,j).behavior.trial,1),1);
    end
    nonReachTrials=intersect(neurons(2,j).trials,find(~reachTrials{j}));
    coh=neurons(2,j).behavior.trial.coh;
    coh(coh==0.756)=0.75;
    cohs=unique(coh(nonReachTrials));
    binnedCoh=zeros(length(nonReachTrials),1);
    binCounts=zeros(2,length(cohs));
    for i=1:length(cohs)
        binnedCoh(:,i)=discretize(coh(nonReachTrials),[0,cohs(i),1]);
        binCounts(:,i)=arrayfun(@(x) nnz(binnedCoh(:,i)==x),1:2);
    end
    [~,splitInd]=min(abs(diff(binCounts)));
    difficulty{j}=zeros(length(coh),1);
    difficulty{j}(nonReachTrials)=binnedCoh(:,splitInd);
end

for j=1:length(blocks)
    if ismember(j,[7,8,9,10,12:length(blocks)])
        reachTrialsEsa{j}=blocks(j).trial.respondedReach;
    else
        reachTrialsEsa{j}=false(size(blocks(j).trial,1),1);
    end
    nonReachTrials=find(blocks(j).trial.responded & blocks(j).trial.confidenceTrial);
    
    coh=blocks(j).trial.coh;
    coh(coh==0.756)=0.75;
    cohs=unique(coh(nonReachTrials));
    binnedCoh=zeros(length(nonReachTrials),1);
    binCounts=zeros(2,length(cohs));
    for i=1:length(cohs)
        binnedCoh(:,i)=discretize(coh(nonReachTrials),[0,cohs(i),1]);
        binCounts(:,i)=arrayfun(@(x) nnz(binnedCoh(:,i)==x),1:2);
    end
    [~,splitInd]=min(abs(diff(binCounts)));
    difficulty{j}=zeros(length(coh),1);
    difficulty{j}(nonReachTrials)=binnedCoh(:,splitInd);
end
%% Store some plotting-related variables
eventnames={'Fix','Stim','Move','Fdbk'};
colors=get(gca,'ColorOrder');
cellgroups={"GPe","STN","GPi",["Voa/Vop","Vim"]};
figtitles={"GPe","STN","GPi",["Motor","Thalamus"]};
datafile={'GPe','STN','GPi','thal'};
signame={'GPe','STN','GPi','Thal'};
%%
%% Condition-independent analysis

% Now we use extractFRESA to extract trial-average and individual-trial
% firing rates for all neurons on entire spiking activity channels. These
% array are organized as neurons x trial type x time x trial. Trial types
% can be automatically separated basedo on multiple criteria. For example,
% if a trial has attributes [a,b,c,d], we can specify possible values of
% [a,b,c,d] to collect as a trial type. [a,b,c,d] values for all trials in
% each neuron/ESA channel should first be concatenated [A,B,C,D], where A
% is a vector of [a1,a2,...]', the attribute a for all trials. Below,
% typeComps contains this concatenated matrix of trial attributes. The
% possible combinations are specified in types. An attribute can be ignored
% using NaN. We use this feature later.

% Combine all trials together within each neuron

typeComps{1,1}={arrayfun(@(y) neurons(2,y).behavior.trial.responded,1:size(neurons,2),'uniformoutput',false)',reachTrials'};

typeComps{1,2}={arrayfun(@(y) blocks(y).trial.responded,1:length(blocks),'uniformoutput',false)',reachTrialsEsa'};
        
types{1,1}=[1,0]; %We would like only a single trial type: all responded non-reach trials
types{1,2}=[1,0];
        
[frsAll,frsAlltrial,trialnumAll,leadmappingAll,preinds,postinds,pretimes,posttimes,cuminds,type]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,[],[],[],zeros(144,1),ones(144,1));
%Above function extracts data aligned to fixation, stimulus onset, movement
%onset and feedback.
%These periods are concatenated together. Cuminds denotes the boundaries of
%concatenated data. preinds and postinds refer to the indices before and
%after each event we have extracted. Our convention is to usethe  index 401
%to refer to the event of interest. So preinds=391, means we extracted up
%to 10 indices before the event. Pretimes and posttimes are the times
%before and after each event that we have extracted.

% Select valid trials. Z-score the data relative to the other 3 periods.
mu=mean(frsAlltrial(:,:,cuminds(2)+1:end,:),[2,3,4],'omitnan');
stdev=std(frsAlltrial(:,:,cuminds(2)+1:end,:),[],[2,3,4],'omitnan');
frsAlltrial=(frsAlltrial-mu)./stdev;
frsAll=mean(frsAlltrial,4,'omitnan');
trialnumAll=sum(any(~isnan(frsAlltrial(:,:,cuminds(2)+1:end,:)),3),4);
%% Unit statistics
 
eventtimes=401-preinds+cuminds(1:end-1)+1;
baselinewindow=[cuminds(2),eventtimes(2)-1];
movwindow=[eventtimes(3)-25,eventtimes(3)+25]; %250 ms before and after movement onset
movwindowbins=[movwindow(1),movwindow(1)+floor((eventtimes(4)-movwindow(1)+1)/10)*10-1]; %make divisible by bins of length 10 (100 ms)
nbins=(movwindowbins(2)-movwindowbins(1)+1)/10;

unitSum=table;
unitSum.Area=figtitles';
for m=1:4 % for each node of interest (GPe, STN, GPi, thalamus)
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    frsSub=frsAll(subSamp,:);
    
    pbins=NaN(size(frsSub,1),nbins);
    bingt=NaN(size(frsSub,1),nbins);
    for j=1:size(frsSub,1)
        frbins=(reshape(frsSub(j,movwindowbins(1):movwindowbins(2)),10,nbins)); %mean firing rate in non-overlapping 100 ms windows in movement window
        bingt(j,:)=mean(frbins)>mean(frsSub(j,baselinewindow(1):baselinewindow(2))); %bins with increased firing rate
        for i=1:nbins
            pbins(j,i)=ranksum(squeeze(frsSub(j,baselinewindow(1):baselinewindow(2))),frbins(:,i)); %p-value of firing rate changes
        end
    end
    
    pAll=NaN(size(frsSub,1),1);
    meanseg=NaN(size(frsSub,1),2);
    for i=1:size(frsSub,1)
        meanseg(i,1)=mean(squeeze(frsSub(i,baselinewindow(1):baselinewindow(2)))); %mean firing rate in stimulus window
        meanseg(i,2)=mean(squeeze(frsSub(i,movwindow(1):movwindow(2)))); %mean firign rate in movement window
        pAll(i)=ranksum(squeeze(frsSub(i,baselinewindow(1):baselinewindow(2))),squeeze(frsSub(i,movwindow(1):movwindow(2)))); %p-value comparing the two
    end
    gtunits=(meanseg(:,2)>meanseg(:,1)) & pAll<0.05; %units with increased firing rate
    pbinsgt=pbins(gtunits,:); %which non-overlapping 100 ms bins are individually significant 
    bingt2=bingt(gtunits,:);
    [~,I]=sort(pbinsgt,2);
    indsgt=sub2ind([nnz(gtunits),nbins],(repmat((1:nnz(gtunits))',1,nbins)),I);
    unitSum.Total(m)=nnz(subSamp);
    unitSum.Greater(m)=nnz(gtunits);
    unitSum.GreaterSustained(m)=nnz(sum(pbinsgt(indsgt)<(0.05./(nbins:-1:1)) & bingt2(indsgt),2)>round(0.75*nbins));
    unitSum.GreaterID{m}=find(gtunits);
    
    
    ltunits=(meanseg(:,2)<meanseg(:,1)) & pAll<0.05; %units with increased firing rate
    pbinslt=pbins(ltunits,:); %which non-overlapping 100 ms bins are individually significant 
    binlt2=~bingt(ltunits,:);
    [~,I]=sort(pbinslt,2);
    indslt=sub2ind([nnz(ltunits),nbins],(repmat((1:nnz(ltunits))',1,nbins)),I);
    unitSum.Less(m)=nnz(ltunits);
    unitSum.LessSustained(m)=nnz(sum(pbinslt(indslt)<(0.05./(nbins:-1:1)) & binlt2(indslt),2)>round(0.75*nbins));
    unitSum.LessID{m}=find(ltunits);    
end

unitSum.GreaterFrac=unitSum.Greater./unitSum.Total;
unitSum.LessFrac=unitSum.Less./unitSum.Total;
unitSum.GreaterSustainedFrac=unitSum.GreaterSustained./unitSum.Total;
unitSum.LessSustainedFrac=unitSum.LessSustained./unitSum.Total;

%% Condition independent firing rates Fig 1
f=gcf;
set(f,'units','normalized');
cellgroups={"GPe","STN","GPi",["Voa/Vop","Vim"]};
figtitles=["GPe","STN","GPi","Motor Thalamus"];
datafile={'GPe','STN','GPi','Thal'};
signame={'GPe','STN','GPi','Thal'};

% Perform hierarchical clustering of responses. The number of clusters
% is chosen for illustration.

nClusts=[5,6,3,4];


% Some variables for plotting
pos=[{18:3:24},{13:3:22},{15},{14:3:23}];
thresh=[0.8 0.8 0.8 0.5];
for m=1:4 % for each area
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    frsSub=frsAll(subSamp,:);
    % PCA of responses
    [coeff,score,~,~,explained]=pca(squeeze(frsSub(:,(cuminds(2)+1):end))');
    nCoeffs=find(cumsum(explained)>85,1); % Use the number of principal components needed to explain 85% of variance
    Z=linkage(coeff(:,1:nCoeffs),'ward');
    
    [H,~,ord]=dendrogram(Z,0);
    [~,celltypes,outperm]=dendrogram(Z,nClusts(m),'reorder',ord);
    celltypesall{m}=celltypes;
    outpermall{m}=outperm;
    
    nclust=arrayfun(@(x) nnz(celltypes==outperm(x)),1:nClusts(m));
    
    [H,~,ord]=dendrogram(Z,0);
    cellplotord{m}=ord;
    
    
    %lines in dendrograms are plotted in triplets
    H=H(end-(nClusts(m)-2):end);
    for i=1:(nClusts(m)-1)
        YData(i,:)=H(i).YData;
        XData(i,:)=H(i).XData;
    end
    YData=YData(1:(nClusts(m)-1),:);
    XData=XData(1:(nClusts(m)-1),:);
    YData(YData<thresh(m))=thresh(m); %threshold the lines so we dont go too far into the tree
    %find lines that don't go all the way to our threshold but are the end of
    %the tree
    %all points in the tree should be at least paired. those that are not are
    %the ones that should be extended
    [uniqueY,ia,ic]=unique(YData);
    uniqueEndpoints=find(arrayfun(@(x) nnz(ic==x),1:length(uniqueY))==1);
    uniqueEndpoints=find(ismember(ic,uniqueEndpoints));
    YData(uniqueEndpoints)=thresh(m);
    close gcf
    
    ax(m)=subplot(8,3,pos{m});
    
    frsSub=permute(frsSub,[1,3,2]);
    l=plotFR(frsSub,0.01,401,preinds,postinds,0.2,colors,eventnames,[],[]);
    xticks=get(gca,'XTick');
    xticklabels=get(gca,'XTickLabel');
    
    cla
    hold on
    for j=3:4
        blockinds=(cuminds(j)+1):(cuminds(j+1)-1);
        imagesc((blockinds)+(j-1)*20,1,squeeze(frsSub(ord,:,blockinds)),[-0.5 0.5])
    end
    if m==2
        c(m)=colorbar('westoutside');
        c(m).Label.String='Spiking activity (z-score)';
        c(m).Position=[0.94 0.08 0.01 0.28];
        c(m).Label.FontSize=6;
        c(m).Label.Position(1)=-3;
    end
    ylim([0 nnz(subSamp)+1]);
    
    YData=(YData-min(YData,[],'all'))./range(YData,'all');
    for i=1:(nClusts(m)-1)
        plot(-(YData(i,:))*80+cuminds(3)+20,XData(i,:),'color','k','linewidth',1);
    end
    xlim([cuminds(3)-80 cuminds(end)+80]);
    
    clustlines=cumsum(nclust);
    clustlines=[0,clustlines(1:end-1);clustlines];
    clustlines=clustlines+[1;0];
    plot((cuminds(3)+30).*ones(2,nClusts(m)),clustlines,'color','k','linewidth',1);
    
    line(repmat((401-preinds(3:end)+cuminds(3:end-1)+[40:20:60]),2,1),repmat([0,nnz(subSamp)+1]',1,2),'color',[0.5 0.5 0.5])
    for j=3:4
        text(401-preinds(j)+cuminds(j)+(j-1)*20-20,nnz(subSamp)+2,eventnames{j},'horizontalAlignment','left','rotation',0,'FontSize',6);
    end
    
    if m==3
        set(gca,'YColor','none','tickdir','out','XTick',xticks*100,'XTickLabel',[],'XTickLabelRotation',70,'FontSize',6);
    else
        set(gca,'YColor','none','tickdir','out','XTick',xticks*100,'XTickLabel',xticklabels,'XTickLabelRotation',70,'FontSize',6);
        xlabel('Time(s)');
    end
    lab=title(figtitles{m},'units','normalized','horizontalalignment','center','FontSize',8,'rotation',0);
    if m==1
        lab.Position=[0.4,1.01];
    else
        lab.Position=[0.4,1.03];
    end
    
end

% Now plot mean firing rates. plotFR is a helper function that operates
% on mean firing rate arrays generated by extractFRESA.
for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    frsSub=frsAll(subSamp,cuminds(3):end);
    
    ax(m+4)=subplot(8,3,3*(m-1)+2);
    set(gca,'tickdir','out','FontSize',7);
    frsSub=permute(frsSub,[1,3,2]);
    title(figtitles{m});
    if m==1
        [l,~,~,l4]=plotFR(frsSub,0.01,401,preinds(3:end),postinds(3:end),0.2,[0 0 0],eventnames(3:end),[],[]);
        for j=1:2
            l4(j).Rotation=0;
        end
    else
        l=plotFR(frsSub,0.01,401,preinds(3:end),postinds(3:end),0.2,[0 0 0],[],[],[]);
    end
    
    if m~=4
        set(gca,'XTickLabel',[]);
    else
        xlabel('Time (s)')
    end
    if m==2
        ylabel('Spiking activity (z-score)')
    elseif m==1
        text(0.5,1.25,'All neurons','units','normalized','horizontalalignment','center')
    end
    
    
    
end

for m=1:4
    ax(m+8)=subplot(8,3,3*(m-1)+3);
    set(gca,'FontSize',7);
    ph(m,:)=pie([unitSum.GreaterFrac(m),1-unitSum.GreaterFrac(m)-unitSum.LessFrac(m),unitSum.LessFrac(m)]);
    for j=2:2:6
        ph(m,j).FontSize=7;
    end
    ax(m+8).Colormap=[colors(5,:);[0.5 0.5 0.5];colors(4,:)];
    if m==4
        pieleg=legend('Increase','No change','Decrease');
        title(pieleg,{'Firing rate'});
        set(pieleg,'ItemTokenSize',[5,17],'FontSize',6);
        tl=title({'Neurons'});
        set(tl,'FontSize',6,'units','normalized');
        tl.Position(2)=-0.4;
    end
end

ax(1).Position=[0.63,0.07,0.28,0.18];
ax(3).Position=[0.63,0.3,0.28,0.07];
ax(2).Position=[0.03,0.07,0.28,0.3];
ax(4).Position=[0.33,0.07,0.28,0.3];
for m=1:4
    ax(m+4).Position=[0.58,0.87-0.115*(m-1),0.24,0.075];
    ax(m+8).Position=[0.875,0.86-0.115*(m-1),0.07,0.15];
end
ax(8).XAxis.FontSize=6;
%% Reach trials
typeComps{1,1}={arrayfun(@(y) neurons(2,y).behavior.trial.responded,1:size(neurons,2),'uniformoutput',false)',reachTrials'};

typeComps{1,2}={arrayfun(@(y) blocks(y).trial.responded,1:length(blocks),'uniformoutput',false)',reachTrialsEsa'};
        
types{1,1}=[0,1]; %now extract reach trials (trial.responded is denoted as 0 for reach trials)
types{1,2}=[0,1];
        
[frsReach,frsReachtrial,trialnumReach,leadmappingReach,preindsreach,postindsreach,pretimesreach,posttimesreach,cumindsreach]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,[],[],[],mu,stdev);
%We are z-scoring relative to the same mean and standard deviation as
%non-reach trials.

%% Reach trials condition-independent figure, Fig S1
for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumReach<3,2);
    frsSub=frsReach(subSamp,cumindsreach(3):end);
    
    ax(m+4)=subplot(4,3,3*(m-1)+1);
    set(gca,'tickdir','out','FontSize',7);
    frsSub=permute(frsSub,[1,3,2]);
    title(figtitles{m});
    if m==1
        [l,~,~,l4]=plotFR(frsSub,0.01,401,preindsreach(3:end),postindsreach(3:end),0.2,[0 0 0],eventnames(3:end),[],[]);
        for j=1:2
            l4(j).Rotation=0;
        end
    else
        l=plotFR(frsSub,0.01,401,preindsreach(3:end),postindsreach(3:end),0.2,[0 0 0],[],[],[]);
    end
    
    if m~=4
        set(gca,'XTickLabel',[]);
    else
        xlabel('Time (s)')
    end
    if m==2
        ylabel('Spiking activity (z-score)')
    elseif m==1
        text(0.5,1.4,'Reach trials','units','normalized','horizontalalignment','center')
    end
    
end

% pos=[{3:5:18},{9:5:19},{4},{5:5:20}];

pos=[{[2,5]},{[8,11]},{3},{6:3:12}];
for m=1:4
    
    subSampMain=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    trialnumSub=trialnumReach(subSampMain);
    frsSub=frsReach(subSampMain,:);
    sublog=trialnumSub>=3;
    nnz(sublog)
    reachCells=find(sublog);
    plotord=intersect(cellplotord{m},reachCells,'stable');
    
    ax(m)=subplot(4,3,pos{m});
    
    frsSub=permute(frsSub,[1,3,2]);
    plotFR(frsSub,0.01,401,preindsreach,postindsreach,0.2,colors,eventnames,[],[]);
    xticks=get(gca,'XTick');
    xticklabels=get(gca,'XTickLabel');
    cla
    
    hold on
    for j=1:4
        blockinds=(cumindsreach(j)+1):(cumindsreach(j+1)-1);
        imagesc((blockinds)+(j-1)*20,1,squeeze(frsSub(plotord,:,blockinds)),[-0.5 0.5])
    end
    xlim([cumindsreach(3)+40,cumindsreach(end)+80]);
    ylim([0 nnz(sublog)+1]);
    
    line(repmat((401-preindsreach+cumindsreach(1:end-1)+[0:20:60]),2,1),repmat([0,nnz(sublog)+1]',1,4),'color',[0.5 0.5 0.5])
    
    if ismember(m,[1,3])
        set(gca,'YColor','none','tickdir','out','XTick',xticks*100,'XTickLabel',[],'XTickLabelRotation',70,'FontSize',6);
        for j=3:4
            text(401-preindsreach(j)+cumindsreach(j)+(j-1)*20-20,nnz(sublog)+2,eventnames{j},'horizontalAlignment','left','rotation',0,'FontSize',6);
        end
    else
        set(gca,'YColor','none','tickdir','out','XTick',xticks*100,'XTickLabel',xticklabels,'XTickLabelRotation',70,'FontSize',6);
        xlabel('Time(s)');
    end
    
    lab=title(figtitles{m},'units','normalized','horizontalalignment','center','FontSize',8,'rotation',0);
    if ismember(m,1:2)
        lab.Position=[0.4,1.03];
    elseif m==3
        lab.Position=[0.4,1.1];
    else
        lab.Position=[0.4,1.02];
    end
    
    
end
c=colorbar('westoutside');
c.Label.String='Spiking activity (z-score)';
c.Position=[0.33 0.3 0.01 0.4];
c.Label.FontSize=6;
c.Label.Position(1)=-3;
%%
%% Individual neuron analyses by confidence and side

%Form data matrices organized by confidence and side.
%Our attributes are [responded, reachTrials, confidence, correct, and
%side]. We care about responded, non-reach trials. So the first entries
%will be [1,0]. We do not care about whether the trial is correct, so the
%fourth entry is NaN. Alternatively, this column can be removed from the
%attribute matrix.

typeComps{1,1}={arrayfun(@(y) neurons(2,y).behavior.trial.responded,1:size(neurons,2),'uniformoutput',false)',...
    reachTrials',arrayfun(@(y) neurons(2,y).behavior.trial.confidence,1:size(neurons,2),'uniformoutput',false)',...
    arrayfun(@(y) neurons(2,y).behavior.trial.correct,1:size(neurons,2),'uniformoutput',false)',...
    arrayfun(@(y) neurons(2,y).behavior.trial.response,1:size(neurons,2),'uniformoutput',false)'};

typeComps{1,2}={arrayfun(@(y) blocks(y).trial.responded,1:length(blocks),'uniformoutput',false)',...
    reachTrialsEsa',arrayfun(@(y) blocks(y).trial.confidence,1:length(blocks),'uniformoutput',false)',...
    arrayfun(@(y) blocks(y).trial.correct,1:length(blocks),'uniformoutput',false)',...
    arrayfun(@(y) blocks(y).trial.response,1:length(blocks),'uniformoutput',false)'};

types{1,1}=...
           [1,0,1,NaN,1;
            1,0,1,NaN,2;
            1,0,2,NaN,1;
            1,0,2,NaN,2];
            
types{1,2}=...
           [1,0,1,NaN,1;
            1,0,1,NaN,2;
            1,0,2,NaN,1;
            1,0,2,NaN,2];
        
        
[frsconfside,frsconfsidetrial,trialnumconfside,~,preindsconfside,postindsconfside,pretimesconfside,posttimesconfside,cumindsconfside,typeconfside,muconfside,stdevconfside,trialinfoconfside]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,[],[],[],mu,stdev);
side=cellfun(@(x) strcmp(x(1),'L'), leadmappingAll.PathAO)+1; %for each neuron, 1 for right, 2 for left
frsconfside(side==1,:,:)=frsconfside(side==1,[2,1,4,3],:); %flip right and left as needed to form ipsi and contra
frsconfsidetrial(side==1,:,:,:)=frsconfsidetrial(side==1,[2,1,4,3],:,:);
trialnumconfside(side==1,:)=trialnumconfside(side==1,[2,1,4,3]);
trialinfoconfside(side==1,:,:,:)=trialinfoconfside(side==1,[2,1,4,3],:,:);

%For analyzing encoding at the level of individual neurons, we want to use
%analysis windows based on the median reaction time of the session from
%which that neuron was recorded. The extracted timepoints in the previously
%generated data matrixes restrict analysis to a common set of bounds across
%all neurons which is overly restricted. Therefore, we make a new data
%matrix where we extend more times after stimulus onset and before movement
%onset. A lot of these time points will be a NaN for most units. We then
%restrict analysis within each neuron in a loop in the next block.

pretimesconfsidenew=[pretimesconfside(1:2),-2,pretimesconfside(4)];
posttimesconfsidenew=[posttimesconfside(1),2,posttimesconfside(3:4)];
[frsconfsidenew,frsconfsidetrialnew,~,~,preindsconfsidenew,postindsconfsidenew,~,~,cumindsconfsidenew]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,pretimesconfsidenew,posttimesconfsidenew,[],mu,stdev);
side=cellfun(@(x) strcmp(x(1),'L'), leadmappingAll.PathAO)+1; %for each neuron, 1 for right, 2 for left
frsconfsidenew(side==1,:,:)=frsconfsidenew(side==1,[2,1,4,3],:);
frsconfsidetrialnew(side==1,:,:,:)=frsconfsidetrialnew(side==1,[2,1,4,3],:,:);

%Do the same for reach trials
types{1,1}=...
           [0,1,1,NaN,1;
            0,1,1,NaN,2;
            0,1,2,NaN,1;
            0,1,2,NaN,2];
            
types{1,2}=...
           [0,1,1,NaN,1;
            0,1,1,NaN,2;
            0,1,2,NaN,1;
            0,1,2,NaN,2];
        
[frsconfsidereach,frsconfsidereachtrial,trialnumconfsidereach,~,preindsconfsidereach,postindsconfsidereach,pretimesconfsidereach,posttimesconfsidereach,cumindsconfsidereach,typeconfsidereach]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,[],[],[],mu,stdev);
side=cellfun(@(x) strcmp(x(1),'L'), leadmappingAll.PathAO)+1; %for each neuron, 1 for right, 2 for left
frsconfsidereach(side==1,:,:)=frsconfsidereach(side==1,[2,1,4,3],:);
frsconfsidereachtrial(side==1,:,:,:)=frsconfsidereachtrial(side==1,[2,1,4,3],:,:);
trialnumconfsidereach(side==1,:)=trialnumconfsidereach(side==1,[2,1,4,3]);

% Firing rates separated by up and down reach trials
typeComps{1,1}={arrayfun(@(y) neurons(2,y).behavior.trial.responded,1:size(neurons,2),'uniformoutput',false)',...
    reachTrials',arrayfun(@(y) neurons(2,y).behavior.trial.confidence,1:size(neurons,2),'uniformoutput',false)',...
    arrayfun(@(y) neurons(2,y).behavior.trial.response,1:size(neurons,2),'uniformoutput',false)'};

typeComps{1,2}={arrayfun(@(y) blocks(y).trial.responded,1:length(blocks),'uniformoutput',false)',...
    reachTrialsEsa',arrayfun(@(y) blocks(y).trial.confidence,1:length(blocks),'uniformoutput',false)',...
    arrayfun(@(y) blocks(y).trial.response,1:length(blocks),'uniformoutput',false)'};

types{1,1}=...
           [0,1,1,NaN;
            0,1,2,NaN];
            
types{1,2}=...
           [0,1,1,NaN;
            0,1,2,NaN];
        
[frssplitreach,frssplitreachtrial,trialnumsplitreach,~,preindssplitreach,postindssplitreach,pretimessplitreach,posttimessplitreach,cumindssplitreach]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping);
eventtimesreach=(401-preindssplitreach(1:end)+cumindssplitreach(1:end-1))'+1;
%% Find significant periods of firing rate modulation
% We will use the cluster mass test to determine periods of statistically
% significant firing rate modulation. 
pcellconfside=cell(4,1); % all cluster-corrected p-values for all times
cellindsconfside=cell(4,1); % classification of neurons by significance in periods of interest

%some helper variables
intsig=cell(4,1);
frsSub2=cell(2,1);

eventtimes=(401-preindsconfsidenew(1:end)+cumindsconfsidenew(1:end-1))'+1;

% define periods of interest
bounds(3,:)=[eventtimes(3),eventtimes(4)-1]; %movement onset until feedback
bounds(4,:)=[eventtimes(4),cumindsconfsidenew(end)]; % post-feedback
%periods 1 and 2 will be individualized based on the reaction time within
%each session

confsideTable=table;
tic

median_rt=zeros(length(blocks),1);
for i=1:length(blocks)
    % RT is defined as movement onset (column 10) minus stimulus onset (column 4)
    median_rt(i)=median(diff(blocks(i).tev1_trials(blocks(i).trial.responded & blocks(i).trial.confidenceTrial,[4,10]),[],2),'omitnan');
end

blockid=zeros(height(leadmappingAll),1); %assign an identifier for each session for each FR/ESA channel
for i=1:height(leadmappingAll)
    if leadmappingAll.neuron(i)
        for j=1:length(blocks)
            if isequaln(neurons(2,leadmappingAll.id(i)).behavior,blocks(j))
                blockid(i)=j;
                break;
            end
        end
    else
        blockid(i)=leadmappingAll.id(i);
    end
end
leadmappingAll.blockid=blockid;

for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    leadmappingSub=leadmappingAll(subSamp,:);
    trialnumSub=trialnumconfside(subSamp,:);
    frsSubtrial=frsconfsidetrialnew(subSamp,:,:,:);
    frsSub=frsconfsidenew(subSamp,:,:);
    
    frsSubReachtrial=frssplitreachtrial(subSamp,:,:,:);
    frsSubReach=frssplitreach(subSamp,:,:);
    trialnumreachsub=trialnumsplitreach(subSamp,:);
    
    %each neuron will be classified within each block as significant or
    %non-significant for confidence, side, or the interaction of the two.
    cellindsconfside{m}=NaN(nnz(subSamp),4,3); 
    intsig{m}=NaN(nnz(subSamp),4,3);
    pcellconfside{m}=NaN(3,size(frsSub,3),nnz(subSamp));
    
    frsSubtrial2=NaN(nnz(subSamp),2,2,cumindsconfsidenew(end),max(trialnumconfside,[],'all'));
    
    %split the four trial types (confidence/side) into a 2x2
    %(confidence/side) arrangement
    frsSubtrial2(:,1,:,:,:)=frsSubtrial(:,1:2,:,:);
    frsSubtrial2(:,2,:,:,:)=frsSubtrial(:,3:4,:,:);
    
    %now create arrays separated by low/high confidence irrespective of
    %side and the converse.
    frsSub2{1}=mean(permute(reshape(permute(frsSubtrial,[1,3,4,2]),size(frsSubtrial,1),size(frsSubtrial,3),2*size(frsSubtrial,4),2),[1,4,2,3]),4,'omitnan');
    frsSub2{2}=mean(permute(reshape(permute(frsSubtrial(:,[1,3,2,4],:,:),[1,3,4,2]),size(frsSubtrial,1),size(frsSubtrial,3),2*size(frsSubtrial,4),2),[1,4,2,3]),4,'omitnan');
    
    for k=1:nnz(subSamp)
        if all(sum(reshape(trialnumSub(k,[1,2,3,4,1,3,2,4]),2,[]))>3)
            
            rtIter=median_rt(leadmappingSub.blockid(k));
            inds=[(cumindsconfsidenew(2)+1):(eventtimes(2)+round((rtIter/2)*100)),(eventtimes(3)-round((rtIter/2)*100)):cumindsconfsidenew(end)];
            frstrialcell=squeeze(frsSubtrial2(k,:,:,inds,:));
            
            %Perform cluster mass test for each neuron.
            [~,pcellconfside{m}(:,inds,k)]=clust_mass_1d_lme_unpaired(frstrialcell,0.1,0.05,300);
            
            for j=1:4
                if ~ismember(j,1:2)
                    boundsIter=bounds(j,:);
                elseif j==2
                    boundsIter=[(eventtimes(3)-round((rtIter/2)*100)),(eventtimes(3)-26)]; % movement onset - RT/2
                elseif j==1
                    boundsIter=[eventtimes(2),(eventtimes(2)+round((rtIter/2)*100)-1)]; % stimulus onset + RT/2
                end
                
                % If the firing rates are significantly modulated by the
                % interation of confidence/side, do further analysis to
                % classify the modulation.
                pout=pcellconfside{m}(3,:,k); % interaction effect p-values
                pout(1:(boundsIter(1)-1))=NaN; %restrict the analysis to the time period of interest
                pout((boundsIter(2)+1):end)=NaN;
                sigind=pout<0.05;
                if any(sigind)
                    meansTime=squeeze(mean(frsSubtrial(k,:,sigind,:),3,'omitnan')); %averaging firing rate for each trial within the significant period
                    pint=NaN(2,2);
                    pint(2,1)=ranksum(meansTime(1,:)',meansTime(2,:)'); %compare firing rates of the different trial types
                    pint(2,2)=ranksum(meansTime(3,:)',meansTime(4,:)');
                    pint(1,1)=ranksum(meansTime(1,:)',meansTime(3,:)');
                    pint(1,2)=ranksum(meansTime(2,:)',meansTime(4,:)');
                    piter=reshape(pint,4,1);
                    [piter,sortind]=sort(piter);
                    hiter=false(4,1);
                    hiter(sortind)=piter<(0.05./(4:-1:1)'); % Holm-Bonferroni correction
                    hint=reshape(hiter,2,2);
                    
                    signdiff=NaN(2,2); %direction of effect
                    signdiff(2,1)=sign(median(meansTime(1,:),'omitnan')-median(meansTime(2,:),'omitnan'));
                    signdiff(2,2)=sign(median(meansTime(3,:),'omitnan')-median(meansTime(4,:),'omitnan'));
                    signdiff(1,1)=sign(median(meansTime(1,:),'omitnan')-median(meansTime(3,:),'omitnan'));
                    signdiff(1,2)=sign(median(meansTime(2,:),'omitnan')-median(meansTime(4,:),'omitnan'));
                    for l=1:2
                        %consider each possible effect, one at a time. l=1
                        %is confidence, l=2 is side. If one set of p-values
                        %is significant for confidence that means there is
                        %significant modulation by confidence but only for
                        %ipsi trials, or only for contra trials. We
                        %classify this as a confidence-modulated neuron.
                        if sum(hint(l,:))==1
                            if signdiff(l,hint(l,:))==-1
                                cellindsconfside{m}(k,j,l)=1; % direction of modulation
                            else
                                cellindsconfside{m}(k,j,l)=2;
                            end
                            intsig{m}(k,j,l)=find(hint(l,:)); % which subgroup was significant
                        elseif sum(hint(l,:))==2 && signdiff(l,1)==signdiff(l,2)
                            % If both subgroups are significant, and the
                            % direction of the effect is the same, the cell
                            % is significantly modulated. The interaction
                            % effect was significant in this case becasue
                            % the size of the modulation varied by
                            % subgroup.
%                             cellindsconfside{m}(k,j,l)=3;
                            if signdiff(l,1)==-1
                                cellindsconfside{m}(k,j,l)=1;
                            else
                                cellindsconfside{m}(k,j,l)=2;
                            end
                        elseif sum(hint(l,:))==2 && signdiff(l,1)~=signdiff(l,2)
                            % If both subgrousp are significant but in
                            % opposite directions.
                            cellindsconfside{m}(k,j,l)=4;
                            intsig{m}(k,j,l)=0;
                        end
                    end
                end
                
                % Determine if main effects are significant in time periods
                % of interest.
                for l=1:2
                    pout=pcellconfside{m}(l,:,k);
                    pout(1:(boundsIter(1)-1))=NaN;
                    pout((boundsIter(2)+1):end)=NaN;
                    
                    poutint=pcellconfside{m}(3,:,k);
                    poutint(1:(boundsIter(1)-1))=NaN;
                    poutint((boundsIter(2)+1):end)=NaN;

                      if any(pout<0.05)
                        if mean(frsSub2{l}(k,1,pout<0.05))<mean(frsSub2{l}(k,2,pout<0.05))
                            cellindsconfside{m}(k,j,l)=1;
                        else
                            cellindsconfside{m}(k,j,l)=2;
                        end
                        intsig{m}(k,j,l)=NaN;
                      end
                end
                
                
            end
            
        else %if there are insufficient trials
            cellindsconfside{m}(k,[2,3])=0;
        end
        
    end
    %Calculate some summary statistics
    confsideTable.SelectiveNeuronsPos{m}=squeeze(sum(cellindsconfside{m}==1));
    confsideTable.SelectiveNeuronsNeg{m}=squeeze(sum(cellindsconfside{m}==2));
    confsideTable.SelectiveNeurons{m}=confsideTable.SelectiveNeuronsPos{m}+confsideTable.SelectiveNeuronsNeg{m};
    confsideTable.SelectiveNeurons{m}=squeeze(sum(~isnan(cellindsconfside{m})));
    confsideTable.SelectiveNeuronsBoth{m}=squeeze(sum(ismember(cellindsconfside{m},[1,2,3])));
    confsideTable.SelectiveNeuronsOne{m}=squeeze(sum(cellindsconfside{m}==4));
    confsideTable.SelectiveNeuronsFrac{m}=confsideTable.SelectiveNeurons{m}./squeeze(sum(cellindsconfside{m}~=0));
    confsideTable.SelectiveneuronsPvalue{m}=binocdf(confsideTable.SelectiveNeurons{m},squeeze(sum(cellindsconfside{m}~=0)),0.05,'upper');
    toc
end
%%
%% Combine behavoral data across subjects (for illustration only)
for i=1:length(blocks)
    pathao=blocks(i).pathao;
    [~,pathao]=fileparts(pathao);
    blocklead(i)=string(pathao);
end
[~,cellblock]=ismember(string(leadmappingAll.PathAO),blocklead);

blocks2=vertcat(blocks(1),blocks(2));
for i=3:length(blocks)
    blocks2=vertcat(blocks2,blocks(i));
end

trialblock=repelem((1:length(blocks))',arrayfun(@(x) height(blocks(x).trial),1:length(blocks)));

maxposcohs=3;
for i=1:length(blocks)
    
    rt=blocks2.tev1_trials(:,10)-blocks2.tev1_trials(:,4);
    responded=blocks2.trial.responded & blocks2.trial.confidenceTrial & ~isnan(rt);
    coh=blocks2.trial.coh(trialblock==i & responded);
    correct=blocks2.trial.correct(trialblock==i & responded);
    
    rt=rt(trialblock==i & responded);
    rt=(rt-mean(rt,'omitnan'))./std(rt,'omitnan');
    
    cohs=unique(coh);
    poscohs=cohs(cohs>0);
    
    %     acc=arrayfun(@(x) nnz(correct(coh==x))./nnz(coh==x),cohs);
    
    ct=0;
    while length(poscohs)>maxposcohs
        
        
        acc=arrayfun(@(x) nnz(correct(coh==x))./nnz(coh==x),poscohs);
        [~,ind]=min(diff(acc));
        newInd=ind+1;
        
        
        coh(coh==poscohs(ind))=poscohs(newInd);
        cohs=unique(coh);
        poscohs=cohs(cohs>0);
        ct=ct+1;
        
    end
    
    
    for j=1:length(poscohs)
        coh(coh==poscohs(j))=j;
    end
    
    blocks2.trial.coh(trialblock==i & responded)=coh;
    blocks2.trial.responded=responded;
    blocks2.trial.rt(trialblock==i & responded)=rt;
    
    
end

blocks2.metrics=rmfield(blocks2.metrics,{'cohs','p','p_se','rt','rt_se','cohsConf','pConf','p_seConf','rtConf','rt_seConf','cohxaxis'});
blocks2.calcMetrics(0);
%%
%%
%Expand the reach response matrix by padding with NaN so that itss
%dimension match the non-reach trials. This will allow us to analyze
%corresponding time windows across reach and non-reach trials.
frsconfsidereachtrial2=NaN(size(frsconfsidetrialnew,1),size(frsconfsidetrialnew,2),size(frsconfsidetrialnew,3),size(frsconfsidereachtrial,4));
eventtimes=(401-preindsconfsidenew(1:end)+cumindsconfsidenew(1:end-1))'+1;
eventtimesreach=(401-preindsconfsidereach(1:end)+cumindsconfsidereach(1:end-1))'+1;
preindscommon=preindsconfsidenew;
postindscommon=postindsconfsidenew;
preindscommon(preindsconfsidenew<preindsconfsidereach)=preindsconfsidereach(preindsconfsidenew<preindsconfsidereach);
postindscommon(postindsconfsidenew>postindsconfsidereach)=postindsconfsidereach(postindsconfsidenew>postindsconfsidereach);
for j=1:length(eventtimes)
    frsconfsidereachtrial2(:,:,eventtimes(j)+((preindscommon(j)-401):(postindscommon(j)-401)),:)=frsconfsidereachtrial(:,:,eventtimesreach(j)+((preindscommon(j)-401):(postindscommon(j)-401)),:);
end
%%
%Calculate effect size of confidence and choice firing rate modulations
%during significant windows on decision trials. Calculate the effect size
%in corresponding windows on reach trials.

frsDecCat=cell(4,2); % decision effect size, brain area x effect type (confidence/side)
frsReachCat=cell(4,2);% reach effect size
effectDiff=cell(4,2); % differnce in effect magnitude
meancomps=cat(3,[1,3;2,4],[1,2;3,4]); %when the significant effect is only a specific subgroup of trials this will allow comparison of the correct subgroup
boundsNew=[eventtimes(2),cumindsconfsidenew(3);... % time windows of interest
    cumindsconfsidenew(3)+1,eventtimes(3)-1;...
    eventtimes(3),eventtimes(4)-1;...
    eventtimes(4),cumindsconfsidenew(end)];
for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    frsSubtrial=frsconfsidetrialnew(subSamp,:,:,:);
    frsSubReachtrial=frsconfsidereachtrial2(subSamp,:,:,:);
    trialnumreachsub=trialnumconfsidereach(subSamp,:);
    
    % Determine which neurons have enough reach trials for analysis. We
    % require all possible subsets of trials which will be compared to have at least 3 trials. 
    sublog=all(sum(reshape(trialnumreachsub(:,[1,2,3,4,1,3,2,4]),[],2,4),2)>=3,3);
    reachcells=find(sublog);
    
    %trials separated by confidence
    frsSubtrial3{1}=permute(reshape(permute(frsSubtrial,[1,3,4,2]),size(frsSubtrial,1),size(frsSubtrial,3),2*size(frsSubtrial,4),2),[1,4,2,3]);
    
    %trials separated by side
    frsSubtrial3{2}=permute(reshape(permute(frsSubtrial(:,[1,3,2,4],:,:),[1,3,4,2]),size(frsSubtrial,1),size(frsSubtrial,3),2*size(frsSubtrial,4),2),[1,4,2,3]);
    
    %same for reach trials
    frsSubReachtrial3{1}=permute(reshape(permute(frsSubReachtrial,[1,3,4,2]),size(frsSubReachtrial,1),size(frsSubReachtrial,3),2*size(frsSubReachtrial,4),2),[1,4,2,3]);
    frsSubReachtrial3{2}=permute(reshape(permute(frsSubReachtrial(:,[1,3,2,4],:,:),[1,3,4,2]),size(frsSubReachtrial,1),size(frsSubReachtrial,3),2*size(frsSubReachtrial,4),2),[1,4,2,3]);
    
    
    for l=1:2 %confidence or choice
        %find neurons with significant confidnence or choice modulation
        %which have enough reach trials
        reachcellsSub=intersect(find(any(cellindsconfside{m}(:,2:3,l)>0,2)),reachcells);
        frsDecCat{m,l}=NaN(nnz(subSamp),1); %pre-allocate per neuron effect size vector
        frsReachCat{m,l}=NaN(nnz(subSamp),1);
        effectDiff{m,l}=[];
        for k=1:length(reachcellsSub)
            
            %Find time periods with significant modulation on decision
            %trials for which we have data on reach trials.
            %pre-allocate empty vectors
            meanDecCat=[];
            meanReachCat=[];
            reachtimes=false(0);
            decTrials=[];
            reachTrialsmat=[];
            for j=2:3 %consider only movemement preparation and movement periods
                if ismember(cellindsconfside{m}(reachcellsSub(k),j,l),[1,2]) %for simple confidence or choice effects
                    
                    %create a logical vector of significant times 
                    sigtimes=pcellconfside{m}(l,:,reachcellsSub(k))<0.05;
                    sigtimes(1:boundsNew(j,1)-1)=false;
                    sigtimes(boundsNew(j,2)+1:end)=false;
                    if nnz(sigtimes)==0 %if no significant main effect, but the neuron was classified as modulated, populate the significant times from the interaction effect
                        sigtimes=pcellconfside{m}(3,:,reachcellsSub(k))<0.05;
                        sigtimes(1:boundsNew(j,1)-1)=false;
                        sigtimes(boundsNew(j,2)+1:end)=false;
                    end
                elseif ismember(cellindsconfside{m}(reachcellsSub(k),j,l),4) %for complex effects go straight to the interaction effect
                    sigtimes=pcellconfside{m}(3,:,reachcellsSub(k))<0.05;
                    sigtimes(1:boundsNew(j,1)-1)=false;
                    sigtimes(boundsNew(j,2)+1:end)=false;
                end
                if ismember(cellindsconfside{m}(reachcellsSub(k),j,l),[1,2]) && isnan(intsig{m}(reachcellsSub(k),j,l))
                    meanDecCatIter=permute(mean(frsSubtrial3{l}(reachcellsSub(k),:,sigtimes,:),4,'omitnan'),[2,3,4,1]);
                    meanReachCatIter=permute(mean(frsSubReachtrial3{l}(reachcellsSub(k),:,sigtimes,:),4,'omitnan'),[2,3,4,1]);
                    
                    reachtimesIter=all(sum(~isnan(frsSubReachtrial3{l}(reachcellsSub(k),:,sigtimes,:)),4)>2);
                    
                    decIter=frsSubtrial3{l}(reachcellsSub(k),:,sigtimes,:);
                    reachIter=frsSubReachtrial3{l}(reachcellsSub(k),:,sigtimes,:);
%                 elseif cellindsconfside{m}(reachcellsSub(k),j,l)==4
                elseif ismember(cellindsconfside{m}(reachcellsSub(k),j,l),[1,2,3,4]) && ~isnan(intsig{m}(reachcellsSub(k),j,l))
                    ind=intsig{m}(reachcellsSub(k),j,l);
                    if ind>0
                        %average across trials for each significant time
                        %period in the relevant subgroups
                        meanDecCatIter=permute(mean(frsSubtrial(reachcellsSub(k),meancomps(ind,:,l),sigtimes,:),4,'omitnan'),[2,3,4,1]);
                        meanReachCatIter=permute(mean(frsSubReachtrial(reachcellsSub(k),meancomps(ind,:,l),sigtimes,:),4,'omitnan'),[2,3,4,1]);
                        
                        %logical vector of significant timepoints
                        reachtimesIter=all(sum(~isnan(frsSubReachtrial(reachcellsSub(k),meancomps(ind,:,l),sigtimes,:)),4)>2);
                        
                        decIter=NaN(1,2,nnz(sigtimes),size(frsSubtrial3{l},4));
                        reachIter=NaN(1,2,nnz(sigtimes),size(frsSubReachtrial3{l},4));
                    elseif ind==0 %when effect sign changes depending on the subgroup 
                        comps=meancomps(:,:,l);
                        comps(2,:)=fliplr(comps(2,:)); %flip the order of subtraction on the second subgroup
                        
                        meanDecCatIter=permute(mean(cat(4,frsSubtrial(reachcellsSub(k),comps(1,:),sigtimes,:),frsSubtrial(reachcellsSub(k),comps(2,:),sigtimes,:)),4,'omitnan'),[2,3,4,1]);
                        meanReachCatIter=permute(mean(cat(4,frsSubReachtrial(reachcellsSub(k),comps(1,:),sigtimes,:),frsSubReachtrial(reachcellsSub(k),comps(2,:),sigtimes,:)),4,'omitnan'),[2,3,4,1]);
                        
                        reachtimesIter=sum(sum(~isnan(frsSubReachtrial(reachcellsSub(k),comps(1,:),sigtimes,:)),4),2)>2 & ...
                            sum(sum(~isnan(frsSubReachtrial(reachcellsSub(k),comps(2,:),sigtimes,:)),4),2)>2;
                        
                    end
                end
                if ~isnan(cellindsconfside{m}(reachcellsSub(k),j,l))
                    meanDecCat=[meanDecCat,meanDecCatIter]; %collect the effect sizes and times of interest
                    meanReachCat=[meanReachCat,meanReachCatIter];
                    reachtimes=[reachtimes,permute(reachtimesIter,[1,3,2])];
                end
            end
            %difference of effect size (decision-reach) for each neuron
            effectDiff{m,l}(k)=mean(abs(diff(meanDecCat(:,reachtimes)))-abs(diff(meanReachCat(:,reachtimes))));
            frsDecCat{m,l}(reachcellsSub(k))=mean(abs(diff(meanDecCat(:,reachtimes)))); % decision effect size
            frsReachCat{m,l}(reachcellsSub(k))=mean(abs(diff(meanReachCat(:,reachtimes)))); % reach effect size
            
            
        end
        
    end
end
%%
%% Effect size comparison (Fig S3)
effSize=cellfun(@(x) mean(x,'omitnan'), cat(3,frsDecCat,frsReachCat));
effSize_se=cellfun(@(x) std(x,'omitnan')./sqrt(nnz(~isnan(x))), cat(3,frsDecCat,frsReachCat));
h=cellfun(@(x) signrank(x)<0.05,effectDiff);
b=[];
for m=1:4
    hold on   
    
    b(m,:)=bar((1:4.8:5.8)+(m-1),effSize(m,:,1),0.05,'FaceColor',colors(m+3,:));
    bar((1.35:4.8:6.15)+(m-1),effSize(m,:,2),0.05,'EdgeColor',colors(m+3,:),'FaceColor','none','linewidth',1);
    
    errorbar((1:4.8:5.8)+(m-1),effSize(m,:,1),effSize_se(m,:,1),'color','k','linestyle','none','CapSize',0);
    errorbar((1.35:4.8:6.15)+(m-1),effSize(m,:,2),effSize_se(m,:,2),'color','k','linestyle','none','CapSize',0);
%     line(repmat([1,1.4]+m-1,size(frsDecCat{m,1},1),1)',[frsDecCat{m,1},frsReachCat{m,1}]','color',[0.5 0.5 0.5])
%     line(repmat([5.8,6.2]+m-1,size(frsDecCat{m,2},1),1)',[frsDecCat{m,2},frsReachCat{m,2}]','color',[0.5 0.5 0.5])
%     xticks=2.5:4.8:7.3;
    xticks=reshape(([1.175:4.175]+[0;4.8])',[],1);
    set(gca,'box','off','tickdir','out','fontsize',7,'XLim',[0 10],'YLim',[0 0.9],...
        'XTick',xticks,'XTickLabel',signame,'YTick',0:0.2:1)
    title('Effect size (movement and movement preparation)')
    ylab=ylabel('z-scores');
    ylab.FontSize=7;
    
    xval=(1:4.8:5.8)+(m-1);
    xval=xval(h(m,:));
    yval=0.75;
    line(xval,repelem(yval,nnz(h(m,:))),'linestyle','none','marker','*','color','k','markersize',3);
end
xaxis=get(gca,'xaxis');
xaxis.FontSize=6;
text(2.5,0.85,'Confidence','fontsize',8);
text(7.3,0.85,'Choice','fontsize',8);
bleg(1)=bar(20,1,1,'FaceColor','k','EdgeColor','k','linewidth',1);
bleg(2)=bar(21,1,1,'FaceColor','none','EdgeColor','k','linewidth',1);
leg=legend(bleg',["Decision trials","Reach trials"]);
% title(leg2,'Region');
set(leg,'ItemTokenSize',[10,18],'NumColumn',2)
ax=gca;
ylims=ax.YLim;
h=diff(ylims);
blockpos=[4.85,ylims(1)-0.02*h,0.45,0.1*h];
blockpos(1)=((blockpos(1)-ax.XLim(1))/range(ax.XLim))*ax.Position(3)+ax.Position(1);
blockpos(2)=((blockpos(2)-ax.YLim(1))/range(ax.YLim))*ax.Position(4)+ax.Position(2);
blockpos(3)=blockpos(3)/range(ax.XLim)*ax.Position(3);
blockpos(4)=blockpos(4)/range(ax.YLim)*ax.Position(4);
an(j)=annotation('rectangle',blockpos,'FaceColor','w','FaceAlpha',1,'EdgeColor','none');
%%
%% Find neurons modulated by correct/error
% Since confidence and correctness may overlap, we will do a two-factor
% analysis to determine which of these two factors affects firing rates.

% trial attributes: [responded,reachTrial,confidence,correct]
% we would like responded, non reach trials separated by confidence/correct
typeComps{1,1}={arrayfun(@(y) neurons(2,y).behavior.trial.responded,1:size(neurons,2),'uniformoutput',false)',...
    reachTrials',arrayfun(@(y) neurons(2,y).behavior.trial.confidence,1:size(neurons,2),'uniformoutput',false)',...
    arrayfun(@(y) neurons(2,y).behavior.trial.correct,1:size(neurons,2),'uniformoutput',false)'};

typeComps{1,2}={arrayfun(@(y) blocks(y).trial.responded,1:length(blocks),'uniformoutput',false)',...
    reachTrialsEsa',arrayfun(@(y) blocks(y).trial.confidence,1:length(blocks),'uniformoutput',false)',...
    arrayfun(@(y) blocks(y).trial.correct,1:length(blocks),'uniformoutput',false)'};

types{1,1}=...
           [1,0,1,1;
            1,0,1,0;
            1,0,2,1;
            1,0,2,0];
            
types{1,2}=...
           [1,0,1,1;
            1,0,1,0;
            1,0,2,1;
            1,0,2,0];        
        
[frscorr,frscorrtrial,trialnumcorr,~,preindscorr,postindscorr,pretimescorr,posttimescorr,cumindscorr,typescorr]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,[],[],[],mu,stdev);
%%
%Find the significant time windows and effect sizes. This analysis
%corresponds to what was adone above for confidence/choice.
pcell_fdbk=cell(4,1);
cellinds_fdbk=cell(4,1);
intsig_fdbk=cell(4,1);
frsSigmain=cell(4,1);
eventtimes=(401-preindscorr(1:end)+cumindscorr(1:end-1))'+1;
bounds=[eventtimes(4)+1,cumindscorr(end)];
fdbkTable=table;
tic
for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    trialnumSub=trialnumcorr(subSamp,:);
    frsSubtrial=frscorrtrial(subSamp,:,bounds(1):bounds(2),:);
    frsSubtrial2=NaN(nnz(subSamp),2,2,size(frsSubtrial,3),max(trialnumcorr,[],'all'));
    frsSubtrial2(:,1,:,:,:)=frsSubtrial(:,1:2,:,:);
    frsSubtrial2(:,2,:,:,:)=frsSubtrial(:,3:4,:,:);
    frsSub=mean(frsSubtrial2,5,'omitnan');
    frsSigmain{m}=NaN(size(frsSub));
    
    frsSub2{1}=mean(permute(reshape(permute(frsSubtrial,[1,3,4,2]),size(frsSubtrial,1),bounds(2)-bounds(1)+1,2*size(frsSubtrial,4),2),[1,4,2,3]),4,'omitnan');
    frsSub2{2}=mean(permute(reshape(permute(frsSubtrial(:,[1,3,2,4],:,:),[1,3,4,2]),size(frsSubtrial,1),bounds(2)-bounds(1)+1,2*size(frsSubtrial,4),2),[1,4,2,3]),4,'omitnan');
    pcell_fdbk{m}=NaN(3,bounds(2)-bounds(1)+1,nnz(subSamp));
    cellinds_fdbk{m}=NaN(nnz(subSamp),3);
    intsig_fdbk{m}=NaN(nnz(subSamp),2);
    for k=1:nnz(subSamp)
        %Some subjects do not have enough incorrect trials to analyze.
        %Restrict our search for significant neurons and time periods to
        %those with enough incorrect trials
        if trialnumSub(k,2)+trialnumSub(k,4)>3
            [~,pcell_fdbk{m}(:,:,k)]=clust_mass_1d_lme_unpaired(squeeze(frsSubtrial2(k,:,:,:,:)),0.1,0.05,300);
                       
            pout=pcell_fdbk{m}(3,:,k);
            sigind=pout<0.05;
            if any(sigind)
                meansTime=squeeze(mean(frsSubtrial(k,:,sigind,:),3,'omitnan'));
                pint=NaN(2,2);
                pint(2,1)=ranksum(meansTime(1,:)',meansTime(2,:)');
                pint(2,2)=ranksum(meansTime(3,:)',meansTime(4,:)');
                pint(1,1)=ranksum(meansTime(1,:)',meansTime(3,:)');
                pint(1,2)=ranksum(meansTime(2,:)',meansTime(4,:)');
                piter=reshape(pint,4,1);
                [piter,sortind]=sort(piter);
                hiter=false(4,1);
                hiter(sortind)=piter<(0.05./(4:-1:1)');
                hint=reshape(hiter,2,2);
                
                signdiff=NaN(2,2);
                signdiff(2,1)=sign(median(meansTime(1,:),'omitnan')-median(meansTime(2,:),'omitnan'));
                signdiff(2,2)=sign(median(meansTime(3,:),'omitnan')-median(meansTime(4,:),'omitnan'));
                signdiff(1,1)=sign(median(meansTime(1,:),'omitnan')-median(meansTime(3,:),'omitnan'));
                signdiff(1,2)=sign(median(meansTime(2,:),'omitnan')-median(meansTime(4,:),'omitnan'));
                for l=1:2
                    if sum(hint(l,:))==1
                        cellinds_fdbk{m}(k,l)=4;
                        intsig{m}(k,j,l)=find(hint(l,:));
                    elseif sum(hint(l,:))==2 && signdiff(l,1)==signdiff(l,2)
                        cellinds_fdbk{m}(k,l)=3;
                    elseif sum(hint(l,:))==2 && signdiff(l,1)~=signdiff(l,2)
                        cellinds_fdbk{m}(k,l)=4;
                        intsig_fdbk{m}(k,l)=0;
                    end
                end
            end
            
            for l=1:2
                pout=pcell_fdbk{m}(l,:,k);
                                
                if any(pout<0.05)
                    if mean(frsSub2{l}(k,1,pout<0.05))<mean(frsSub2{l}(k,2,pout<0.05))
                        cellinds_fdbk{m}(k,l)=1;
                    else
                        cellinds_fdbk{m}(k,l)=2;
                    end
                end
            end
            
        else
            cellinds_fdbk{m}(k,:)=0;
        end
        
    end
    %Create summary table
    fdbkTable.SelectiveNeuronsPos(m,:)=sum(cellinds_fdbk{m}==1);
    fdbkTable.SelectiveNeuronsNeg(m,:)=sum(cellinds_fdbk{m}==2);
    fdbkTable.SelectiveNeurons(m,:)=fdbkTable.SelectiveNeuronsPos(m,:)+fdbkTable.SelectiveNeuronsNeg(m,:);
    fdbkTable.SelectiveNeuronsFrac(m,:)=fdbkTable.SelectiveNeurons(m,:)./sum(cellinds_fdbk{m}~=0);
    fdbkTable.SelectiveneuronsPvalue(m,:)=binocdf(fdbkTable.SelectiveNeurons(m,:),sum(cellinds_fdbk{m}~=0),0.05,'upper');
    toc
end
%%
frsOutCat=cell(4,1);
meancomps=[1,2;3,4];
boundsNew=[eventtimes(4),cumindscorr(end)];
for m=[2,4]
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    frsSubtrial=frscorrtrial(subSamp,:,boundsNew(1):boundsNew(2),:);    
    
    frsSubtrial3=permute(reshape(permute(frsSubtrial(:,[1,3,2,4],:,:),[1,3,4,2]),size(frsSubtrial,1),size(frsSubtrial,3),2*size(frsSubtrial,4),2),[1,4,2,3]);
       
    frsOutCat{m}=NaN(nnz(subSamp),1);
    sigCells=find(any(cellinds_fdbk{m}(:,2)>0,2));
    for k=1:length(sigCells)
        
        if ismember(cellinds_fdbk{m}(sigCells(k),2),[1,2])
            sigtimes=pcell_fdbk{m}(2,:,sigCells(k))<0.05;
        elseif ismember(cellinds_fdbk{m}(sigCells(k),2),[3,4])
            sigtimes=pcell_fdbk{m}(3,:,sigCells(k))<0.05;
        end
        if ismember(cellinds_fdbk{m}(sigCells(k),2),[1,2,3])
            meanDecCat=permute(mean(frsSubtrial3(sigCells(k),:,sigtimes,:),4,'omitnan'),[2,3,4,1]);
        elseif cellinds_fdbk{m}(sigCells(k),2)==4
            ind=intsig_fdbk{m}(sigCells(k),2);
            if ind>0
                meanDecCat=permute(mean(frsSubtrial(sigCells(k),meancomps(ind,:),sigtimes,:),4,'omitnan'),[2,3,4,1]);
            elseif ind==0
                comps=meancomps;
                comps(2,:)=fliplr(comps(2,:));
                
                meanDecCatIter=permute(mean(cat(4,frsSubtrial(sigCells(k),comps(1,:),sigtimes,:),frsSubtrial(sigCells(k),comps(2,:),sigtimes,:)),4,'omitnan'),[2,3,4,1]);
            end
        end
        
        frsOutCat{m}(sigCells(k))=mean(abs(diff(meanDecCat)));
    end
        
end
%% Figure 2
figure

%chronometric and psychometric functions across all subjects
trialblockresponded=categorical(trialblock(responded));
responded=blocks2.trial.responded & blocks2.trial.confidenceTrial;
correct=blocks2.trial.correct(responded);
coh=categorical(blocks2.trial.coh(responded));
conf=categorical(blocks2.trial.confidence(responded));
combinedCat=trialblockresponded.*coh.*conf;
p=calcGroupMean(correct,combinedCat,categories(combinedCat),'binary');
catsCombbined=reshape(categories(combinedCat),2,4,16);
p=reshape(p,2,4,16);
pmean=mean(p,3,'omitnan');
p_se=std(p,[],3,'omitnan')./sqrt(sum(~isnan(p),3));
rt=blocks2.trial.rt(responded);
rtcat=calcGroupMean(rt,combinedCat,categories(combinedCat),'continuous');
rtcat=reshape(rtcat,2,4,16);
rtmean=mean(rtcat,3,'omitnan');
rt_se=std(rtcat,[],3,'omitnan')./sqrt(sum(~isnan(rtcat),3));
cohs=1:4;

ax(1,1)=subplot(6,4,[1,5]);
hold on
%fit logistic psychometric function
funp=@(param,x) param(2)./(1+exp(-param(1).*(x-param(3))));
for i=1:2
%     plot(metrics.fitxaxis,metrics.psmfit(i,:),'color',colors(i,:),'linewidth',1.5);
%     errorbar(metrics.cohs-0.02+(i-1)*0.04,metrics.pConf(:,i),...
%         metrics.pConf(:,i)-metrics.p_seConf(:,1,i),metrics.p_seConf(:,2,i)-metrics.pConf(:,i),...
%         'o','color',colors(i,:),'MarkerFaceColor',colors(i,:),'capsize',0,'linewidth',2,'MarkerSize',5)
    x=[repelem(cohs,round(pmean(i,:)*1000)),repelem(cohs,1000-round(pmean(i,:)*1000))];
    y=repelem(repelem([1,0],4),[round(pmean(i,:)*1000),1000-round(pmean(i,:)*1000)]);
    logfit=nlinfit(x,y,funp,[1,1,0]);
    xfit=linspace(cohs(1),cohs(end),100);
    plot(xfit,funp(logfit,xfit),'color',colors(i,:),'linewidth',1)
    errorbar(cohs-0.06+(i-1)*0.12,pmean(i,:),p_se(i,:),...
        'o','color','k','MarkerFaceColor',colors(i,:),'capsize',0,'linewidth',1,'MarkerSize',5,'MarkerEdgeColor','none')
end
set(gca,'tickdir','out','fontsize',7,'xlim',[0.5 4.5],'XTick',1:4,...
        'XTickLabel',{'Random','Hard','Medium','Easy'},'XTickLabelRotation',15,...
        'YTick',0.5:0.2:0.9);
ylabel('Accuracy');
xaxis=get(gca,'XAxis');
xaxis.FontSize=6;
text(-0.2,1.07,'A','units','normalized','fontsize',16,'fontweight','bold')
%     xlabel('Stimulus strength');

ax(1,2)=subplot(6,4,[2,6]);
hold on
%fit hyperbolic tangent chronometric function
funrt=@(param,x) param(1)./x .* tanh(param(2).*x) + param(3);
for i=1:2
      x=repmat(cohs',size(rtcat,3),1);
      y=reshape(rtcat(i,:,:),[],1);
      rtfit=nlinfit(x,y,funrt,[50,0.1,0]);
      bfit(i)=plot(xfit,funrt(rtfit,xfit),'color',colors(i,:),'linewidth',1);
      errorbar(cohs-0.02+(i-1)*0.04,rtmean(i,:),rt_se(i,:),...
          'o','color','k','MarkerFaceColor',colors(i,:),'capsize',0,'linewidth',1,'MarkerSize',5,'MarkerEdgeColor','none')
end
set(gca,'tickdir','out','fontsize',7,'xlim',[0.5 4.5],'XTick',1:4,...
        'XTickLabel',{'Random','Hard','Medium','Easy'},'XTickLabelRotation',15);
    ylabel('Reaction time (z-score)');
leg=legend(bfit,'Low confidence','High confidence');
set(leg,'ItemTokenSize',[10 18],'fontsize',6);
xaxis=get(gca,'XAxis');
xaxis.FontSize=6;
text(-0.2,1.07,'B','units','normalized','fontsize',16,'fontweight','bold')


% Example neurons
cellsToPlot{1}=[7,30];
cellsToPlot{2}=[43,9];
cellsToPlot{3}=[12,10];
cellsToPlot{4}=[35,42];

f=gcf;
set(f,'units','normalized');
figtitles=["GPe","STN","GPi","Motor Thalamus"];

colorsconfside=zeros(4,3);
colorsconfside([1,3],:)=colors(1:2,:);
colorsconfside(2,:)=mean(colorsconfside(1:2,:));
colorsconfside(4,:)=mean(colorsconfside(3:4,:));

plotLoc=[3,11,4,12];
plotOrd=[1,3,2,4];
ylims1=[-1 1.5;-1.5 3;-0.4 0.75;-0.5 1];
letters=char(65:90);
for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    frsSubtrial=frsconfsidetrial(subSamp,:,:,:);
    
    for i=1:2
        ind=cellsToPlot{m}(i);
        
        frind=frsSubtrial(ind,:,(cumindsconfside(3)+1):cumindsconfside(end),:);
        frind=permute(reshape(permute(frind,[4,3,2,1]),size(frind,4),size(frind,3),[]),[1,3,2]);
        
        axex(plotOrd(m),i)=subplot(6,4,plotLoc(m)+(i-1)*4);
        set(gca,'XTickLabel',[],'FontSize',6,'units','normalized');
        [l,~,l3,l4]=plotFR(frind,0.01,401,preindsconfside(3:end),postindsconfside(3:end),0.2,...
            colorsconfside,eventnames(3:end),[],[]);
        
        if i==1 && plotLoc(m)<=4
            for j=1:2
                l4(j).Rotation=0;
            end
            if plotLoc(m)==3
                ylab=ylabel('Firing rate (z-score)');
                ylab.FontSize=7;
            end
        else
            delete(l4);
        end
        
        
        if i==1
            title(figtitles{m},'fontsize',8);
            text(-0.12,1.2,letters(plotOrd(m)+6),'units','normalized','fontsize',16,'fontweight','bold')
        end
        set(gca,'XTickLabel',[]);
        
        
        if ismember(plotLoc(m),[4,12])
            set(gca,'YTickLabel',[]);
        else
        end
        
    end
    
    if plotLoc(m)==4
        leg=legend(l,'Low conf/contra','Low conf/ipsi','High conf/contra','High conf/ipsi');
        set(leg,'ItemTokenSize',[10,18],'fontsize',6,'NumColumn',2)
    elseif plotLoc(m)==3 && i==1
        text(-0.2,1.03,{'Example';'Units'},'units','normalized','fontsize',12,'fontweight','bold')
    end
end
    

cellsToPlot{2}=[5,6];
cellsToPlot{4}=[25,32];

coloropts=maxdistcolor(10,@sRGB_to_CIELab,'inc',colors(1:2,:));
colorscorr=coloropts([1,4,2,5],:);
colorscorr(2,:)=mean([colorscorr(2,:);[0.5 0.5 0.5]]);
colorscorr(4,:)=mean([colorscorr(4,:);[0.5 0.5 0.5]]);
for m=[2,4]
    
    for i=1:2
        ind=cellsToPlot{m}(i);
        
        subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
        frsSubtrial=frscorrtrial(subSamp,:,:,:);
        frind=frsSubtrial(ind,:,(cumindscorr(3)+1):cumindscorr(end),:);
        frind=permute(reshape(permute(frind,[4,3,2,1]),size(frind,4),size(frind,3),[]),[1,3,2]);
        
        axexcorr(plotOrd(m),i)=subplot(6,4,plotLoc(m)+8+(i-1)*4);
        set(gca,'XTickLabel',[],'FontSize',6,'units','normalized');
        [l,~,l3]=plotFR(frind,0.01,401,preindscorr(3:end),postindscorr(3:end),0.2,...
            colorscorr,[],[],[]);    
        
%         if i==1
%             title(figtitles{m},'fontsize',10);
%         end
        if i==2 && plotLoc(m)>4
            xlabel('Time (s)');
        else
            set(gca,'XTickLabel',[]);
        end
        
        if ismember(plotLoc(m),[4,12])
            set(gca,'YTickLabel',[]);
        else
        end
        if i==1
            text(-0.12,1.13,letters(plotOrd(m)+8),'units','normalized','fontsize',14,'fontweight','bold')
        end
    end
    
    if m==4
        leg=legend(l,'Low conf/correct','Low conf/error','High conf/correct','High conf/error');
        set(leg,'ItemTokenSize',[10,18],'fontsize',6,'NumColumn',2)
    end
end

labels={'Stim','Move prep','Move','Fdbk'};
plotLoc=[1,3,2,4];
ax(2,1)=subplot(6,4,[9,13]);
for m=1:4
    hold on
    totSel=squeeze(sum(any(cellindsconfside{m}(:,1:4,1:2)>0,2)));
    [fracAll,fracAllCI]=binofit(totSel,size(pcellconfside{m},3));
    pvalAll=binocdf(totSel,size(pcellconfside{m},3),0.05,'upper');
    
    totSel=nnz(cellinds_fdbk{m}(:,2)>0);
    denom=nnz(cellinds_fdbk{m}(:,2)~=0);
    [fracAll(3),fracAllCI(3,:)]=binofit(totSel,denom);
    pvalAll(3)=binocdf(totSel,denom,0.05,'upper');  
    
    bar((1:4.8:10.6)+(plotLoc(m)-1),fracAll',0.15,'FaceColor',colors(m+3,:));
    errorbar((1:4.8:10.6)+(plotLoc(m)-1),fracAll,fracAll-fracAllCI(:,1),fracAllCI(:,2)-fracAll,'color','k','linestyle','none','CapSize',0);
    line([0 26],[0.05 0.05],'linestyle','--','color',[0.25 0.25 0.25],'linewidth',1.5);
%     bar((14:4.8:18.8)+(m-1),frac',0.15,'FaceColor',colors(m+3,:));
    xticks=2.5:4.8:12.1;
    set(gca,'box','off','tickdir','out','fontsize',7,'XLim',[0 15],'YLim',[0 1],'XTick',xticks(:),'XTickLabel',{'Confidence','Choice','Outcome'},'XTickLabelRotation',15)
    title('Selective units','fontsize',8)
    ylab=ylabel('Fraction');
    ylab.FontSize=7;
    
    h=pvalAll<0.05;
    xval=(1:4.8:10.6)+(plotLoc(m)-1);
    xval=xval(h);
    yval=0.95;
    line(xval,repelem(yval,nnz(h)),'linestyle','none','marker','*','color','k','markersize',3);
    xaxis=get(gca,'XAxis');
    xaxis.FontSize=6;
end
text(-0.2,1.07,'C','units','normalized','fontsize',16,'fontweight','bold')

ax(3,1)=subplot(6,4,[17,21]);
effSize=cellfun(@(x) mean(x,'omitnan'), [frsDecCat,frsOutCat]);
effSize_se=cellfun(@(x) std(x,'omitnan')./sqrt(nnz(~isnan(x))), [frsDecCat,frsOutCat]);
for m=1:4
    hold on   
    
    bar((1:4.8:10.6)+(plotLoc(m)-1),effSize(m,:),0.15,'FaceColor',colors(m+3,:));
    errorbar((1:4.8:10.6)+(plotLoc(m)-1),effSize(m,:),effSize_se(m,:),'color','k','linestyle','none','CapSize',0);
    xticks=2.5:4.8:12.1;
    set(gca,'box','off','tickdir','out','fontsize',7,'XLim',[0 15],'YLim',[0 1],'XTick',xticks(:),'XTickLabel',{'Confidence','Choice','Outcome'},'XTickLabelRotation',15)
    plotlab=title('Effect size','units','normalized','fontsize',8);
    plotlab.Position(2)=0.9;
    ylab=ylabel('z-scores');
    ylab.FontSize=7;
    xaxis=get(gca,'XAxis');
    xaxis.FontSize=6;
end
text(-0.2,1.07,'E','units','normalized','fontsize',16,'fontweight','bold')

for l=1:2
    ax(l+1,2)=subplot(6,4,[10+(l-1)*8,10+(l-1)*8+4]);
    for m=1:4
        totSel=squeeze(sum(any(cellindsconfside{m}(:,1:4,l)>0,2)));
        [fracAll,fracAllCI]=binofit(totSel,size(pcellconfside{m},3));
        frac=confsideTable.SelectiveNeurons{m}(:,l)./totSel;
        pvalAll=binocdf(totSel,size(pcellconfside{m},3),0.05,'upper');
        pval=confsideTable.SelectiveneuronsPvalue{m}(3,l);
        b(:,m)=bar((1:4.8:15.4)+(plotLoc(m)-1),frac,0.15,'FaceColor',colors(m+3,:));
        hold on

        xticks=2.5:4.8:16.9;
        set(gca,'box','off','tickdir','out','fontsize',7,'XLim',[0 19],'YLim',[0 1],'XTick',xticks(:),'XTickLabel',labels,'XTickLabelRotation',15)
        if l==1
            title({'Confidence';'units'},'fontsize',8,'horizontalalignment','left','units','normalized','position',[0.05,0.9])
        else
            plotlab=title({'Choice units'},'units','normalized','fontsize',8,'horizontalalignment','left','units','normalized','position',[0.05,0.8]);
            plotlab.Position(2)=0.9;
        end
        
%         line(xval,repelem(yval,nnz(h)),'linestyle','none','marker','*','color','k','markersize',3);
        if m==4 && l==1
            xax=get(gca,'XAxis');
            xax.FontSize=7;
        end
        if m==4 && l==2
            leg2=legend(b(1,:),figtitles);
            title(leg2,'Region');
            set(leg2,'ItemTokenSize',[10,18],'NumColumn',4)
            leg2.Position=[0.5601 0.1807 0.1824 0.0595];
            xlab=xlabel('Time window');
            xlab.Units='normalized';
            xlab.Position(2)=-0.2;
        end
        ylab=ylabel('Fraction of selective units');
        ylab.FontSize=7;
        xaxis=get(gca,'XAxis');
        xaxis.FontSize=6;
        
    end
    if l==1
        text(-0.2,1.07,'D','units','normalized','fontsize',16,'fontweight','bold')
    else
        text(-0.2,1.07,'F','units','normalized','fontsize',16,'fontweight','bold')
    end
end


for i=1:3
    for j=1:2
        if i==2
            ax(i,j).Position=[0.05+0.25*(j-1),0.7-0.29*(i-1),0.2,0.25];
        elseif i==3
            ax(i,j).Position=[0.05+0.25*(j-1),0.7-0.33*(i-1),0.2,0.25];
        else
            ax(i,j).Position=[0.05+0.25*(j-1),0.76,0.2,0.2];
        end
    end
end

for m=1:4
    for j=1:2
        axex(m,j).Position=[0.57+0.22*floor((plotOrd(m)-1)/2),0.84-0.125*(j-1)-0.27*floor((m-1)/2),0.21,0.115];
        if m>2
            axexcorr(m,j).Position=[0.57+0.22*(m-3),0.25-0.125*(j-1),0.21,0.115];
        end
    end
end
%%
%% Additional example neurons, Fig S2
cellsToPlot{1}=[10,12,13];
cellsToPlot{2}=[44,47,21];
cellsToPlot{3}=[6,8,11];
cellsToPlot{4}=[31,33,37];
clear ph

f=figure;
set(f,'units','normalized');
figtitles=["GPe","STN","GPi","Motor Thalamus"];

colorsconfside=zeros(4,3);
colorsconfside([1,3],:)=colors(1:2,:);
colorsconfside(2,:)=mean(colorsconfside(1:2,:));
colorsconfside(4,:)=mean(colorsconfside(3:4,:));

ylims1=[-1 1.5;-1.5 3;-0.4 0.75;-0.5 1];
for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    frsSubtrial=frsconfsidetrial(subSamp,:,:,:);
    
    suEventOrd=[2,4,9,8];
    for i=1:3
        ind=cellsToPlot{m}(i);
        
        frind=frsSubtrial(ind,:,(cumindsconfside(3)+1):cumindsconfside(end),:);
        frind=permute(reshape(permute(frind,[4,3,2,1]),size(frind,4),size(frind,3),[]),[1,3,2]);
        
        ax(i,m)=subplot(3,4,(i-1)*4+plotOrd(m));
        set(gca,'XTickLabel',[],'FontSize',6,'units','normalized');
        [l,~,l3,l4]=plotFR(frind,0.01,401,preindsconfside(3:end),postindsconfside(3:end),0.2,...
            colorsconfside,eventnames(3:end),[],[]);
        
        if i==1
            title(figtitles{m},'fontsize',10);
            for j=1:2
                l4(j).Rotation=0;
            end
        else
            delete(l4);
        end
        
        if m>1
            set(gca,'YTickLabel',[]);
        else
            ylabel('Firing rate (z-score)');
            if i==1
                text(-0.25,1.25,'Example units','units','normalized','fontsize',12,'fontweight','bold')
            end
        end
        if i==3
            xlabel('Time (s)')
        else
            set(gca,'XTickLabel',[]);
        end
        
        if m==4 && i==3
            leg=legend(l,'Low conf/ipsi','Low conf/contra','High conf/ipsi','High conf/contra');
            set(leg,'ItemTokenSize',[10,18])
        end
        if m==1
            text(-0.25,1.05,letters((plotOrd(m)-1)*3+i),'units','normalized','fontsize',14,'fontweight','bold');
        else
            text(-0.15,1.05,letters((plotOrd(m)-1)*3+i),'units','normalized','fontsize',14,'fontweight','bold');
        end
    end
end
for m=1:4
    for i=1:3
        ax(i,plotOrd(m)).Position=[0.06+0.24*(m-1),0.645-0.29*(i-1),0.2,0.25];
    end
end
%%
%% Kinematics controls
%Align and extract kinematics. There are some reach trials where no
%movement onset was found. Remove the kinematics of those trials here.
for i=find(cellfun(@nnz,reachTrialsEsa))
    if ~isempty(blocks(i).trialRespondedReach)
        blocks(i).trialRespondedReach=blocks(i).trialRespondedReach(~isnan(blocks(i).trialRespondedReach.moveind),:);
    end
end

%Now extract the kinematics
for i=1:length(blocks)
    blocks(i).alignKinematics(-4:0.01:4,[2,4,10,9]);    
end
%%
[veltrialAllblock,acctrialAllblock]=extractKinematics(blocks,preinds,postinds,type{2},1,'3d');
[veltrialblock,acctrialblock]=extractKinematics(blocks,preindsconfside,postindsconfside,typeconfside{2},1:4,'3d');
[veltrialnew,acctrialnew]=extractKinematics(blocks,preindsconfsidenew,postindsconfsidenew,typeconfside{2},1:4,'3d');
%%
% expand kinematics so that they represent neurons/ESA instead of blocks
% first extract the name of each lead
for i=1:length(blocks)
    pathao=blocks(i).pathao;
    [~,pathao]=fileparts(pathao);
    blocklead(i)=string(pathao);
end
% find the corresponding block for each entry in leadmappingAll
[~,cellblock]=ismember(string(leadmappingAll.PathAO),blocklead);
% expand the arrays using this index

veltrialAll=veltrialAllblock(cellblock,:,:,:,:,:);
acctrialAll=acctrialAllblock(cellblock,:,:,:,:,:);

veltrial=veltrialblock(cellblock,:,:,:,:,:);
acctrial=acctrialblock(cellblock,:,:,:,:,:);

veltrialnew=veltrialnew(cellblock,:,:,:,:,:);
acctrialnew=acctrialnew(cellblock,:,:,:,:,:);
%%
% The above assumes that each neuron/ESA has the same trials (i.e. all
% responded trials. This is not true for some neurons, since some neurons
% are not active for all of the session. Now we have to find those neurons
% and extract their kinematics separately. Doing it this way is faster than
% extracting all >150 neurons/ESA separately since many of them will have
% identical kinematics. 

% Go through all neurons/ESA and make a new type vector for those where the
% trials are different than in the full session
ct=1; % starting index
typenew=cell(0); % preallocate new type vectors
typeAllnew=cell(0); % preallocate new type vectors
ninds=[]; % vector of indices representing neurons that we will extract separately
binds=[]; % behavioral sessions corresponding to those neurons
for i=1:size(veltrial,1)
    % only do this if we are dealing with neurons whose trial numbers are
    % different than those in the corresponding behavior
    if leadmappingAll.neuron(i) && ...
            ~isequaln(neurons(2,leadmappingAll.id(i)).trials,neurons(2,leadmappingAll.id(i)).behavior.metrics.trials)
        ninds=[ninds,i]; % save the neuron index
        binds(ct)=find(leadmappingAll.PathAO(i)==blocklead); %save the corresponding session index
        typenew{ct}=typeconfside{1}{i}; %copy the original type vector
        n=length(typenew{ct});
        % replace the type of trials that are not active for the neuron with 0 
        typenew{ct}(setxor(1:n,neurons(2,leadmappingAll.id(i)).trials))=0;
        
        typeAllnew{ct}=type{1}{i}; %copy the original type vector
        n=length(typeAllnew{ct});
        % replace the type of trials that are not active for the neuron with 0 
        typeAllnew{ct}(setxor(1:n,neurons(2,leadmappingAll.id(i)).trials))=0;
        
        ct=ct+1;
    end
end
%extract new arrays ignoring type 0
[veltrialAll2,acctrialAll2]=extractKinematics(blocks(binds),preinds,postinds,typeAllnew,1,'3d');
[veltrial2,acctrial2]=extractKinematics(blocks(binds),preindsconfside,postindsconfside,typenew,1:4,'3d');
[veltrialnew2,acctrialnew2]=extractKinematics(blocks(binds),preindsconfsidenew,postindsconfsidenew,typenew,1:4,'3d');
%%
%replace the old arrays with the new ones for the separately extracted
%neurons

veltrialAll(ninds,:,:,:,:,1:size(veltrialAll2,6))=veltrialAll2;
acctrialAll(ninds,:,:,:,:,1:size(acctrialAll2,6))=acctrialAll2;
veltrialAll(ninds,:,:,:,:,size(veltrialAll2,6)+1:end)=NaN;
acctrialAll(ninds,:,:,:,:,size(veltrialAll2,6)+1:end)=NaN;

veltrial(ninds,:,:,:,:,1:size(veltrial2,6))=veltrial2;
acctrial(ninds,:,:,:,:,1:size(acctrial2,6))=acctrial2;
veltrial(ninds,:,:,:,:,size(veltrial2,6)+1:end)=NaN;
acctrial(ninds,:,:,:,:,size(veltrial2,6)+1:end)=NaN;

veltrialnew(ninds,:,:,:,:,1:size(veltrialnew2,6))=veltrialnew2;
acctrialnew(ninds,:,:,:,:,1:size(acctrialnew2,6))=acctrialnew2;
veltrialnew(ninds,:,:,:,:,size(veltrialnew2,6)+1:end)=NaN;
acctrialnew(ninds,:,:,:,:,size(veltrialnew2,6)+1:end)=NaN;
%%
side=cellfun(@(x) strcmp(x(1),'L'), leadmappingAll.PathAO)+1; %for each neuron, 1 for right, 2 for left
%flip right and left as needed to form ipsi and contra
veltrial(side==1,:,:,:)=veltrial(side==1,[2,1,4,3],:,:);
acctrial(side==1,:,:,:)=acctrial(side==1,[2,1,4,3],:,:);

veltrialnew(side==1,:,:,:)=veltrialnew(side==1,[2,1,4,3],:,:);
acctrialnew(side==1,:,:,:)=acctrialnew(side==1,[2,1,4,3],:,:);
%%
veltrialAll=squeeze(veltrialAll(:,:,:,4,:,:));
acctrialAll=squeeze(acctrialAll(:,:,:,4,:,:));

veltrial=squeeze(veltrial(:,:,:,4,:,:));
acctrial=squeeze(acctrial(:,:,:,4,:,:));

veltrialnew=squeeze(veltrialnew(:,:,:,4,:,:));
acctrialnew=squeeze(acctrialnew(:,:,:,4,:,:));
%%
muVel=mean(veltrialAll(:,cuminds(2)+1:end,:),[2,3],'omitnan');
stdevVel=std(veltrialAll(:,cuminds(2)+1:end,:),[],[2,3],'omitnan');
% 
muAcc=mean(acctrialAll(:,cuminds(2)+1:end,:),[2,3],'omitnan');
stdevAcc=std(acctrialAll(:,cuminds(2)+1:end,:),[],[2,3],'omitnan');

% z-score 
veltrial=(veltrial-muVel)./stdevVel;
veltrialnew=(veltrialnew-muVel)./stdevVel;

acctrial=(acctrial-muAcc)./stdevAcc;
acctrialnew=(acctrialnew-muAcc)./stdevAcc;

%%
%example neurons
cellsToPlot{1}=[7,30];
cellsToPlot{2}=[43,9];
cellsToPlot{3}=[12,10];
cellsToPlot{4}=[35,42];

niter=100;

eventtimes=(401-preindsconfside(1:end)+cumindsconfside(1:end-1))'+1;
resampbound=eventtimes(3:4)-cumindsconfside(3);

for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    frsSubtrial=frsconfsidetrial(subSamp,:,:,:);
    trialnumSub=trialnumconfside(subSamp,:);
    ind=cellsToPlot{m}(1);
    
    %extract firing rate and velocity profiles for the example cell
    frind=frsSubtrial(ind,:,(cumindsconfside(3)+1):cumindsconfside(end),:);
    frind=permute(reshape(permute(frind,[4,3,2,1]),size(frind,4),size(frind,3),[]),[1,3,2]);
    
    velSubtrial=veltrial(subSamp,:,:,:);
    velind=velSubtrial(ind,:,(cumindsconfside(3)+1):cumindsconfside(end),:);
    velind=permute(reshape(permute(velind,[4,3,2,1]),size(velind,4),size(velind,3),[]),[1,3,2]);
    
    trialnumind=[sum(trialnumSub(ind,[1,2])),sum(trialnumSub(ind,[3,4]))];
    
    frind2=NaN(max(trialnumind),2,cumindsconfside(end)-cumindsconfside(3));
    velind2=NaN(max(trialnumind),2,cumindsconfside(end)-cumindsconfside(3));
    
    % collapse across choices (i.e. form arrays separated by high and low
    % confidence irrespective of choice)
    for i=1:2
        k=2*(i-1)+1;
        frind2(1:trialnumSub(ind,k),i,:)=frind(1:trialnumSub(ind,k),k,:);
        frind2((trialnumSub(ind,k)+1):(trialnumSub(ind,k)+trialnumSub(ind,k+1)),i,:)=frind(1:trialnumSub(ind,k+1),k+1,:);
        
        velind2(1:trialnumSub(ind,k),i,:)=velind(1:trialnumSub(ind,k),k,:);
        velind2((trialnumSub(ind,k)+1):(trialnumSub(ind,k)+trialnumSub(ind,k+1)),i,:)=velind(1:trialnumSub(ind,k+1),k+1,:);
    end
    
    % Find a resampling of trials that makes the velocity profiles similar.
    [x,y,xind,yind]=equalizeDist(squeeze(velind2(1:trialnumind(1),1,resampbound(1):resampbound(2)))',...
        squeeze(velind2(1:trialnumind(2),2,resampbound(1):resampbound(2)))',niter,10);
    
    velindresamp=NaN([size(velind2),niter]);
    frindresamp=NaN([size(frind2),niter]);
    for i=1:niter
        %resample the velocity and firing rate profiles according to the
        %resampling indices generated above
        velindresamp(1:trialnumind(1),1,:,i)=velind2(xind(:,i),1,:);
        velindresamp(1:trialnumind(2),2,:,i)=velind2(yind(:,i),2,:);
        
        frindresamp(1:trialnumind(1),1,:,i)=frind2(xind(:,i),1,:);
        frindresamp(1:trialnumind(2),2,:,i)=frind2(yind(:,i),2,:);
    end
    
end
%%
frsCat=cell(4,2);
frsCatResamp=cell(4,2);
velCat=cell(4,2,2);
velCatResamp=cell(4,2,2);
effectDiff=cell(4,2);

frsResamp=cell(4,1);
velResamp=cell(4,1);
frsconf=cell(4,1);
velconf=cell(4,1);

eventtimes=(401-preindsconfsidenew(1:end)+cumindsconfsidenew(1:end-1))'+1;
boundsNew=[eventtimes(2),cumindsconfsidenew(3);...
    cumindsconfsidenew(3)+1,eventtimes(3)-1;...
    eventtimes(3),eventtimes(4)-1;...
    eventtimes(4),eventtimes(4)+40];

resampbound=eventtimes(3:4);
niter=100;

%indices needed to convert confsidenew to confside array
convertinds=false(1,cumindsconfsidenew(end));
for j=1:length(eventtimes)
    convertinds(eventtimes(j)+((preindsconfside(j)-401):(postindsconfside(j)-401)))=true;
end

for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumAll<3,2);
    frsSubtrial=frsconfsidetrialnew(subSamp,:,:,:);
    velSubtrial=veltrialnew(subSamp,:,:,:);
    trialnumSub=trialnumconfside(subSamp,:);
    
    %pre-allocate
    for l=1:2
        frsCat{m,l}=NaN(nnz(subSamp),1);
        frsCatResamp{m,l}=NaN(nnz(subSamp),1);
        
        velCat{m,1,l}=NaN(nnz(subSamp),1);
        velCatResamp{m,1,l}=NaN(nnz(subSamp),1);
        velCat{m,2,l}=NaN(nnz(subSamp),1);
        velCatResamp{m,2,l}=NaN(nnz(subSamp),1);
    end
    l=1;
    
    
    frsResamp{m}=NaN(nnz(subSamp),2,cumindsconfside(end));
    velResamp{m}=NaN(nnz(subSamp),2,cumindsconfside(end));
    frsconf{m}=NaN(nnz(subSamp),2,cumindsconfside(end),max(trialnumSub,[],'all'));
    velconf{m}=NaN(nnz(subSamp),2,cumindsconfside(end),max(trialnumSub,[],'all'));
    
    for k=1:nnz(subSamp)
        
        %extract firing rate and velocity profiles as in the previous
        %section
        frind=frsSubtrial(k,:,:,:);
        frind=permute(reshape(permute(frind,[4,3,2,1]),size(frind,4),size(frind,3),[]),[1,3,2]);
        
        velind=velSubtrial(k,:,:,:);
        velind=permute(reshape(permute(velind,[4,3,2,1]),size(velind,4),size(velind,3),[]),[1,3,2]);
        
        trialnumind=[sum(trialnumSub(k,[1,2])),sum(trialnumSub(k,[3,4]))];
        
        frind2=NaN(max(trialnumind),2,size(frind,3));
        velind2=NaN(max(trialnumind),2,size(velind,3));
        for i=1:2
            j=2*(i-1)+1;
            frind2(1:trialnumSub(k,j),i,:)=frind(1:trialnumSub(k,j),j,:);
            frind2((trialnumSub(k,j)+1):(trialnumSub(k,j)+trialnumSub(k,j+1)),i,:)=frind(1:trialnumSub(k,j+1),j+1,:);
            
            velind2(1:trialnumSub(k,j),i,:)=velind(1:trialnumSub(k,j),j,:);
            velind2((trialnumSub(k,j)+1):(trialnumSub(k,j)+trialnumSub(k,j+1)),i,:)=velind(1:trialnumSub(k,j+1),j+1,:);
        end
        
        %resample to equalize velocity ditributions
        if any(ismember(cellindsconfside{m}(k,2:3,l),[1,2,3]))
            [x,y,xind,yind]=equalizeDist(squeeze(velind2(1:trialnumind(1),1,resampbound(1):resampbound(2)))',...
                squeeze(velind2(1:trialnumind(2),2,resampbound(1):resampbound(2)))',niter,50);
            
            velindresamp=NaN([size(velind2),niter]);
            frindresamp=NaN([size(frind2),niter]);
            for i=1:niter
                velindresamp(1:trialnumind(1),1,:,i)=velind2(xind(:,i),1,:);
                velindresamp(1:trialnumind(2),2,:,i)=velind2(yind(:,i),2,:);
                
                frindresamp(1:trialnumind(1),1,:,i)=frind2(xind(:,i),1,:);
                frindresamp(1:trialnumind(2),2,:,i)=frind2(yind(:,i),2,:);
            end
            
            frindresampmean=squeeze(mean(frindresamp,'omitnan'));
            frindresamperr=squeeze(std(frindresampmean,[],3,'omitnan'));
            frindresampmean=squeeze(mean(frindresampmean,3,'omitnan'));
            velindresampmean=squeeze(mean(velindresamp,'omitnan'));
            velindresamperr=squeeze(std(velindresampmean,[],3,'omitnan'));
            velindresampmean=squeeze(mean(velindresampmean,3,'omitnan'));
            
            frsResamp{m}(k,:,:,1)=frindresampmean(:,convertinds);
            frsResamp{m}(k,:,:,2)=frindresamperr(:,convertinds);
            
            frsconf{m}(k,:,:,1:max(trialnumind))=permute(frind2(:,:,convertinds,:),[2,3,1]);
            velconf{m}(k,:,:,1:max(trialnumind))=permute(velind2(:,:,convertinds,:),[2,3,1]);
            
            velResamp{m}(k,:,:,1)=velindresampmean(:,convertinds);
            velResamp{m}(k,:,:,2)=velindresamperr(:,convertinds);
            
            %Calculate effect sizes for firing rate modulation and for
            %difference in firing rates. This correpsonds to the effect
            %size analyses in previous sections.
            meanCat=[];
            meanVel=[];
            meanCatResamp=[];
            meanVelResamp=[];
            sigtimes=false(0);
            for j=2:3
                if ismember(cellindsconfside{m}(k,j,l),[1,2])
                    sigtimes=pcellconfside{m}(l,:,k)<0.05;
                    sigtimes(1:boundsNew(j,1)-1)=false;
                    sigtimes(boundsNew(j,2)+1:end)=false;
                elseif ismember(cellindsconfside{m}(k,j,l),3)
                    sigtimes=pcellconfside{m}(3,:,k)<0.05;
                    sigtimes(1:boundsNew(j,1)-1)=false;
                    sigtimes(boundsNew(j,2)+1:end)=false;
                end
                
                if ismember(cellindsconfside{m}(k,j,l),[1,2,3]) && isnan(intsig{m}(k,j,l))
                    meanCatIter=permute(mean(frind2(:,:,sigtimes),1,'omitnan'),[2,3,1]);
                    meanCatResampIter=permute(mean(frindresamp(:,:,sigtimes,:),1,'omitnan'),[2,3,4,1]);
                    
                    meanVelIter=permute(mean(velind2(:,:,sigtimes),1,'omitnan'),[2,3,1]);
                    meanVelResampIter=permute(mean(velindresamp(:,:,sigtimes,:),1,'omitnan'),[2,3,4,1]);
                end
                
                if ~isnan(cellindsconfside{m}(k,j,l))
                    meanCat=[meanCat,meanCatIter];
                    meanCatResamp=[meanCatResamp,meanCatResampIter];
                    
                    meanVel=[meanVel,meanVelIter];
                    meanVelResamp=[meanVelResamp,meanVelResampIter];
                end
            end
            if ~isempty(meanCat)
                frsCat{m,l}(k)=abs(mean(diff(meanCat)));
                frsCatResamp{m,l}(k)=abs(mean(diff(meanCatResamp),'all'));
                
                velCat{m,l}(k)=abs(mean(diff(meanVel),'omitnan'));
                velCatResamp{m,l}(k)=abs(mean(diff(meanVelResamp),'all','omitnan'));
                
                velCat{m,2}(k)=abs(diff(mean(max(velind2,[],3),'omitnan')));
                velCatResamp{m,2}(k)=abs(mean(diff(mean(max(velindresamp,[],3),'omitnan'),[],2)));
                
            end
            
            meanCat=[];
            meanVel=[];
            meanCatResamp=[];
            meanVelResamp=[];
            sigtimes=false(0);
            for j=4
                if ismember(cellindsconfside{m}(k,j,l),[1,2])
                    sigtimes=pcellconfside{m}(l,:,k)<0.05;
                elseif ismember(cellindsconfside{m}(k,j,l),3)
                    sigtimes=pcellconfside{m}(3,:,k)<0.05;
                end
                sigtimes(1:boundsNew(j,1)-1)=false;
                sigtimes(boundsNew(j,2)+1:end)=false;
                if ismember(cellindsconfside{m}(k,j,l),[1,2,3])
                    meanCatIter=permute(mean(frind2(:,:,sigtimes),1,'omitnan'),[2,3,1]);
                    meanCatResampIter=permute(mean(frindresamp(:,:,sigtimes,:),1,'omitnan'),[2,3,4,1]);
                    
                    meanVelIter=permute(mean(velind2(:,:,sigtimes),1,'omitnan'),[2,3,1]);
                    meanVelResampIter=permute(mean(velindresamp(:,:,sigtimes,:),1,'omitnan'),[2,3,4,1]);
                end
                
                if ~isnan(cellindsconfside{m}(k,j,l))
                    meanCat=[meanCat,meanCatIter];
                    meanCatResamp=[meanCatResamp,meanCatResampIter];
                    
                    meanVel=[meanVel,meanVelIter];
                    meanVelResamp=[meanVelResamp,meanVelResampIter];
                end
            end
            if ~isempty(meanCat)
                frsCat{m,2}(k)=abs(mean(diff(meanCat)));
                frsCatResamp{m,2}(k)=abs(mean(diff(meanCatResamp),'all'));
                
                velCat{m,l,2}(k)=abs(mean(diff(meanVel),'omitnan'));
                velCatResamp{m,l,2}(k)=abs(mean(diff(meanVelResamp),'all','omitnan'));
                
                velCat{m,2,2}(k)=abs(diff(mean(max(velind2,[],3),'omitnan')));
                velCatResamp{m,2,2}(k)=abs(mean(diff(mean(max(velindresamp,[],3),'omitnan'),[],2))); 
            end
            
        end
    end
    
end
%% Plot kinematics correction figure, S4

startind=[0,8,2,10];
withind=[1,5,2,6];

l=gobjects(16,2);
l3=gobjects(16,2);
l4=gobjects(16,2);
ax=gobjects(16,1);
velylim=[15,20,12.5,12.5];
for m=1:4
    
    frsSubtrial=frsconf{m};
    velSubtrial=velconf{m};
    ind=cellsToPlot{m}(1);
    
    muind=muVel(subSamp);
    muind=muind(ind);    
    stdevind=stdevVel(subSamp);
    stdevind=stdevind(ind);
    
    
    plotind=startind(m)+withind(1);
    ax(plotind)=subplot(5,4,plotind);
    set(ax(plotind),'YLim',[-1 2.5]);
    frind=frsSubtrial(ind,:,(cumindsconfside(3)+1):cumindsconfside(end),:);
    frind=permute(reshape(permute(frind,[4,3,2,1]),size(frind,4),size(frind,3),[]),[1,3,2]);
    
    [l(plotind,:),~,l3(plotind,:),l4(plotind,:)]=plotFR(frind,0.01,401,preindsconfside(3:end),postindsconfside(3:end),0.2,...
        colors,eventnames(3:end),[],[]);
    
    if ismember(m,[1,2])
        ylabel('Firing rate (z-score)');
    end
    if m==1
        text(-0.2,1.3,'Example Units','fontsize',12,'fontweight','bold','units','normalized')
    end
    
        title('Data');
    text(1.075,1.2,figtitles{m},'units','normalized','fontweight','bold','horizontalalignment','center')
    
    plotind=startind(m)+withind(2);
    ax(plotind)=subplot(5,4,plotind);

    velind=velSubtrial(ind,:,(cumindsconfside(3)+1):cumindsconfside(end),:);
    velind=permute(reshape(permute(velind,[4,3,2,1]),size(velind,4),size(velind,3),[]),[1,3,2]);
    velind=(velind.*stdevind+muind)/10;
    velind(:,:,270:end)=NaN;
    ylim([0,velylim(m)]);
    
    if ismember(m,[1,2])
        ylabel('Hand speed (cm/s)');
    end
    
    [l(plotind,:),~,l3(plotind,:),l4(plotind,:)]=plotFR(velind,0.01,401,preindsconfside(3:end),postindsconfside(3:end),0.2,...
        colors,eventnames(3:end),[],[]);
    
    if m==1
        leg=legend(l(plotind,:),'Low confidence','High confidence');
        set(leg,'ItemTokenSize',[10 18],'Position',[0.07 0.74 0.12 0.0325])
    end
    
    plotind=startind(m)+withind(3);
    ax(plotind)=subplot(5,4,plotind);
    set(ax(plotind),'YLim',[-1 2.5]);
    frind=squeeze(frsResamp{m}(ind,:,cumindsconfside(3):end,:));
    frindse=squeeze(cat(3,frind(:,:,1)+frind(:,:,2),frind(:,:,1)-frind(:,:,2)));
    frind=squeeze(frind(:,:,1));
    [~,~,~,l4(plotind,:)]=plotFR2(frind,frindse,0.01,401,preindsconfside(3:end),postindsconfside(3:end),0.2,...
        colors,eventnames(3:end),[],[]);
    set(gca,'YTickLabel',[]);
    
    title('Kinematics correction');
    
    plotind=startind(m)+withind(4);
    ax(plotind)=subplot(5,4,plotind);
    ylim([0,velylim(m)]);

    velind=squeeze(velResamp{m}(ind,:,cumindsconfside(3):end,:));
    velindse=squeeze(cat(3,velind(:,:,1)+velind(:,:,2),velind(:,:,1)-velind(:,:,2)));
    velind=squeeze(velind(:,:,1));

    velind=(velind.*stdevind+muind)/10;
    velindse=(velindse.*stdevind+muind)/10;
    [~,~,~,l4(plotind,:)]=plotFR2(velind,velindse,0.01,401,preindsconfside(3:end),postindsconfside(3:end),0.2,...
        colors,eventnames(3:end),[],[]);
    set(gca,'YTickLabel',[]);
    
end

veldiffmean=squeeze(cellfun(@(x) mean(x,'omitnan'),velCat(:,1,:)));
veldiffmean_resamp=squeeze(cellfun(@(x) mean(x,'omitnan'),velCatResamp(:,1,:)));
frsdiffmean=cellfun(@(x) mean(x,'omitnan'),frsCat);
frsdiffmean_resamp=cellfun(@(x) mean(x,'omitnan'),frsCatResamp);

sefun=@(x) std(x,'omitnan')./sqrt(nnz(~isnan(x)));
veldiffse=squeeze(cellfun(@(x) sefun(x),velCat(:,1,:)));
veldiffse_resamp=squeeze(cellfun(@(x) sefun(x),velCatResamp(:,1,:)));
frsdiffse=cellfun(@(x) sefun(x),frsCat);
frsdiffse_resamp=cellfun(@(x) sefun(x),frsCatResamp);

ax(17)=subplot(5,4,[17,18]);

hold on
b=[];
for m=1:4
    b(m,:)=bar(m,frsdiffmean(m,1),0.25,'FaceColor',colors(m+3,:));
    bar(m+0.35,frsdiffmean_resamp(m,1),0.25,'EdgeColor',colors(m+3,:),'FaceColor','none','linewidth',1);
    
    errorbar(m,frsdiffmean(m,1),frsdiffse(m,1),'color','k','linestyle','none','CapSize',0);
    errorbar(m+0.35,frsdiffmean_resamp(m,1),frsdiffse_resamp(m,1),'color','k','linestyle','none','CapSize',0);
    xticks=1.175:1:4.175;
end
ylabel('z-scores')
title('Firing rate modulation by confidence')
text(-0.1,1.15,'All Units','fontsize',12,'fontweight','bold','units','normalized')
set(gca,'tickdir','out','XLim',[0.5 5],'fontsize',7,'XTick',xticks,'XTickLabel',figtitles,'YLim',[0 0.8])

ax(18)=subplot(5,4,[19,20]);

hold on
b=[];
for m=1:4
    b(m,:)=bar(m,veldiffmean(m,1),0.25,'FaceColor',colors(m+3,:));
    bar(m+0.35,veldiffmean_resamp(m,1),0.25,'EdgeColor',colors(m+3,:),'FaceColor','none','linewidth',1);
    
    errorbar(m,veldiffmean(m,1),veldiffse(m,1),'color','k','linestyle','none','CapSize',0);
    errorbar(m+0.35,veldiffmean_resamp(m,1),veldiffse_resamp(m,1),'color','k','linestyle','none','CapSize',0);
    xticks=1.175:1:4.175;
end
bleg(1)=bar(10,1,'FaceColor','k','EdgeColor','k');
bleg(2)=bar(11,1,'FaceColor','none','EdgeColor','k');
leg2=legend(bleg,'Data','Kinematics correction');
set(leg2,'ItemTokenSize',[10 18],'Position',[0.84 0.11 0.14 0.0325])
ylabel({'Mean speed difference';'(z-scores)'})
title('Variation of kinematics with confidence')
set(gca,'tickdir','out','XLim',[0.5 5],'fontsize',7,'XTick',xticks,'XTickLabel',figtitles,'YLim',[0 0.8])

delete(l4(5:end,:));
for i=1:4
    for j=1:2
        l4(i,j).Rotation=0;
        l4(i,j).Position(2)=ax(i).YLim(1)+0.9.*(ax(i).YLim(2)-ax(i).YLim(1));
    end
end

cumindsbreak=cumindsconfside(3:end)-cumindsconfside(3);
for i=1:16
    set(ax(i),'tickdir','out','fontsize',7)
    if i<13
        set(ax(i),'XTickLabel',[]);
    else
        xlabel(ax(i),'Time (s)');
    end
end

for m=1:4
    for i=1:4
        plotind=startind(m)+withind(i);
        ax(plotind).Position=[0.05+floor((m-1)/2)*0.5+floor((i-1)/2)*0.23,...
                              0.8-mod((m-1),2)*0.36-mod((i-1),2)*0.16,0.21,0.14];
        breakX(ax(plotind),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.02,0.25]);
    end
end
ax(17).Position=[0.05,0.03,0.44,0.16];
ax(18).Position=[0.55,0.03,0.44,0.16];
%%
%% Decoding and alignment analyses

%Create firing rates matrices separated by confidence, choice, and correct
%Parameters: [responded,reachTrials,confidence,correct,choice]
%We would like responded, non-reach trials separated by the difference
%combinations of confidence/correct/choice
typeComps{1,1}={arrayfun(@(y) neurons(2,y).behavior.trial.responded,1:size(neurons,2),'uniformoutput',false)',...
    reachTrials',arrayfun(@(y) neurons(2,y).behavior.trial.confidence,1:size(neurons,2),'uniformoutput',false)',...
    arrayfun(@(y) neurons(2,y).behavior.trial.correct,1:size(neurons,2),'uniformoutput',false)',...
    arrayfun(@(y) neurons(2,y).behavior.trial.response,1:size(neurons,2),'uniformoutput',false)'};

typeComps{1,2}={arrayfun(@(y) blocks(y).trial.responded,1:length(blocks),'uniformoutput',false)',...
    reachTrialsEsa',arrayfun(@(y) blocks(y).trial.confidence,1:length(blocks),'uniformoutput',false)',...
    arrayfun(@(y) blocks(y).trial.correct,1:length(blocks),'uniformoutput',false)',...
    arrayfun(@(y) blocks(y).trial.response,1:length(blocks),'uniformoutput',false)'};

types{1,1}=...
           [1,0,1,1,1;
            1,0,1,0,1;
            1,0,2,1,1;
            1,0,2,0,1;
            1,0,1,1,2;
            1,0,1,0,2;
            1,0,2,1,2;
            1,0,2,0,2];
            
types{1,2}=...
           [1,0,1,1,1;
            1,0,1,0,1;
            1,0,2,1,1;
            1,0,2,0,1;
            1,0,1,1,2;
            1,0,1,0,2;
            1,0,2,1,2;
            1,0,2,0,2];
        
[frscorr,frscorrtrial,trialnumcorr,~,preindscorr,postindscorr,pretimescorr,posttimescorr,cumindscorr,typescorr,~,~,trialinfo]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,[],[],[],mu,stdev);
side=cellfun(@(x) strcmp(x(1),'L'), leadmappingAll.PathAO)+1; %for each neuron, 1 for right, 2 for left
frscorr(side==1,:,:)=frscorr(side==1,[5:8,1:4],:);
frscorrtrial(side==1,:,:,:)=frscorrtrial(side==1,[5:8,1:4],:,:);
trialinfo(side==1,:,:,:)=trialinfo(side==1,[5:8,1:4],:,:);
trialside=trialinfo(:,:,:,7);
trialside(side==1,:,:)=-2*(trialside(side==1,:,:)-1.5);
trialside(side==2,:,:)=2*(trialside(side==2,:,:)-1.5);
trialinfo(:,:,:,7)=trialside;
trialinfo(:,:,:,6)=2*(trialinfo(:,:,:,6)-0.5);
trialinfo(:,:,:,5)=2*(trialinfo(:,:,:,5)-1.5);
%contra in row 1, ipsi in row 2

eventtimes=(401-preindscorr(1:end)+cumindscorr(1:end-1))'+1;
frscorr=frscorr(:,:,cumindscorr(2)+1:end);
frscorrtrial=frscorrtrial(:,:,cumindscorr(2)+1:end,:);
trialnumcorr=sum(any(~isnan(frscorrtrial),3),4);
trialinfo(repmat(squeeze(all(isnan(frscorrtrial),3)),1,1,1,7))=NaN;
%%
rng(0);
nreps=500;
nshuff=100;
%%
% The decoding analysis uses a large number of cross-validation folds
% with randomization within each fold to generate statistics. The
% parameters above take approximately one hour to run. The pre-calculated
% result can be loaded here instead. Alternatively, decrease nreps and
% nshuff to make it faster.
pathbase='/Users/Dennis/dots_confidence/derived/data_032026/';
load(fullfile(pathbase,'precalculated_decoding.mat')); %load preassembled decoding analysis
%%
% Skip this if loading pre-calculated analysis.
acc=NaN(size(frscorrtrial,3),size(frscorrtrial,3),4,3,4);
accrand=NaN(nshuff,size(frscorrtrial,3),size(frscorrtrial,3),3,4);
intalign=NaN(size(frscorrtrial,3),size(frscorrtrial,3),4);

tic
for m=1:4
    subSamp=ismember(leadmappingAll.Area,cellgroups{m});
    
    %Decoding analyses require sampling trials from the full dataset. When
    %sampling trials from neurons that were recorded together we would like
    %to sample the same trial across different neurons. To do this we have
    %to keep track of trial identifiers. These are stored in trialinfoSub.
    trialinfoSub=trialinfo(subSamp,:,:,:);
    [~,~,ic]=unique(leadmappingAll.PathAO(subSamp),'stable'); %Keep track of which neurons were recorded together (within same session)
    trialnumSub=trialnumcorr(subSamp,:);
    frsSubtrial=frscorrtrial(subSamp,:,:,:);
    
    %The decoding analysis attempts to decode a particular variable from
    %the firing rates of a single-trial pseudopopulation. This
    %pseudopopulation is randomly sampled from the full dataset and the
    %model is trained on the remaining data. nreps controls how many
    %pseudopopulations we will attempt to decode (essentially
    %cross-validation folds). We can perform randomization of trials within
    %the model to create surrogate data set to determine if our decoding
    %accuracy is statistically significant. nshuff controls how many times
    %to randomize trials within the model - that is, how large is our
    %null hypothesis dataset.
    
    %For each row in frsSubtrial, we supply a set of indicator variables
    %corresponding to confidence/choice/correct. This will allow for
    %decoding all variables in one call.
    [acc(:,:,:,:,m),accrand(:,:,:,:,m)]=pop_decode(frsSubtrial,trialinfoSub,ic,[5,6,7],nreps,[-1,-1,1,1,-1,-1,1,1;1,-1,1,-1,1,-1,1,-1;-1,-1,-1,-1,1,1,1,1]',nshuff,zeros(3));
    %acc is an array of train times x test times x var 1 x var 2 x area.
    %That is for each model trained on one timepointm how well does it
    %decode another time point. When var 1 = var 2, we train and test the
    %model on the same variabe. For example, this can tell us how well
    %confidence can be decoded. We can also attempt to use the model
    %trained on confidence to decode choice (var 1 ~= var 2). This tells us how aligned the
    %encoding of these variables is. 
    
    %var 1 is one of [intercept,confidence,correct,choice]
    %var 2 is one of [confidence,correct,choice]
    % For example, confidence decoding is in page 2x1xm of this array.
    
    toc
    
    %To determine the dynamics of the condition-independent code, split the
    %trials for each neuron into two sets. Model the firing rate of each
    %set as r ~ b_0 + b_conf + b_choice + b_side. nreps controls how many
    %times to do this random split. 
    [~,betasplit]=regfr(frsSubtrial,[1,1,1,1,1,1,1,1,;-1,-1,1,1,-1,-1,1,1;-1,1,-1,1,-1,1,-1,1;-1,-1,-1,-1,1,1,1,1]',[],nreps);
    
    subSamp2=~all(any(isnan(betasplit),[2,5]),[3,4]);
    betasplit=betasplit(subSamp2,:,:,:,:);
    
    x1=permute(betasplit(:,1,:,:,1),[3,1,4,2,5]);
    x2=permute(betasplit(:,1,:,:,2),[3,1,4,2,5]);
    %calculate cosine simmilarity between the condition independent axis
    %(beta value of the intercept).
    intalign(:,:,m)=mean(squeeze(cossim(x1,x2)),3,'omitnan');
end
%%
%Calculation of mean decoding accuracies.
% squeeze(mean(accmean(200:335,2,1,:)>0.65)) %mean decoding accuracy for confidence during movement window
% squeeze(mean(accmean(200:335,4,3,:)>0.65)) %mean decoding accuracy for choice during movement window
accdiag=NaN(4,385);
for m=1:4
accdiag(m,:)=diag(acc(:,:,2,1,m)); %the diagonal is simple decoding analysis. off-diagonal elements are cross-temporal decoding
end

%%
%Use the decoding of shuffled data (accrand) to determine the significance
%of the true decoding. Do this using a 2d cluster mass test.
h=false(385,385,3,4);
for m=1:4
    for i=1:3
        [h(:,:,i,m),~,~,~,threshold]=clusterP2d(acc(:,:,i+1,i,m),permute(accrand(:,:,:,i,m),[2,3,1]),0.1,0.05);           
    end
end
%%
%%
% Let's visaulize how firing rates evolve in the state space consisting of
% behaviorally relevant axes. 
Nshuff=1000;
maxIter=1000;
iterblocks=0:maxIter:Nshuff;
iterblocks(end)=Nshuff;

nbins=5;
cmap=colorcet('L9','N',nbins+1);
bincent=NaN(4,nbins);
t=161:20:241;

scorebinsconfside=NaN(nbins,2,cumindsconfside(end)-cumindsconfside(2),3,4);
scorebinsstdconfside=NaN(nbins,2,cumindsconfside(end)-cumindsconfside(2),3,4,2);

discind=[4,4,4,4];
plotind=[4,4,4,4];


for m=1:4
    
    subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumconfside<2,2);
    
    nUnits=nnz(subSamp);
    trialnumSub=trialnumconfside(subSamp,:);
    frsSubtrial=frsconfsidetrial(subSamp,:,cumindsconfside(2)+1:end,:);
    frsSub=mean(frsSubtrial,4,'omitnan');
    
    %Fit the firing rate model. frsconfsidetrial splits trials by
    %confidence and side. To incorporate trial outcome (correct/incorrect),
    %we have to supply this separately for each trial. We can construct
    %this from trialinfo
    trialout=trialinfoconfside(:,:,:,6);
    trialout=(trialout-0.5)*2;
    trialoutSub=trialout(subSamp,:,:);
    [~,~,ic]=unique(leadmappingAll.PathAO(subSamp),'stable');
    
    beta=regfr(frsSubtrial,[1,1,1,1;-1,-1,1,1;1,-1,1,-1]',trialoutSub);
    
    %Create a bunch of single-trial pseudopopuations. Doing this all at
    %once runs into memory issues. Do it in blocks.
    frspseudopop=NaN(nUnits,size(frsSubtrial,2),size(frsSubtrial,3),Nshuff);
    trialinfo_pseudopop=NaN(nUnits,size(frsSubtrial,2),Nshuff);
    for i=1:(length(iterblocks)-1)
        niter=iterblocks(i+1)-iterblocks(i);
        [frspseudopop(:,:,:,(iterblocks(i)+1):iterblocks(i+1)),trialinfo_iter]=splitTrials(frsSubtrial,trialinfoconfside(subSamp,:,:,:),niter,ic,trialnumSub);
        trialinfo_pseudopop(:,:,(iterblocks(i)+1):iterblocks(i+1))=trialinfo_iter(:,:,:,6);
    end
    
    %Select a timepoint to construct the axes we will use to visualize the
    %data. plotind(4) corresponds to 400 ms after movement onset.
    %Orthogonalize the axes.
    B=[beta(:,1,t(plotind(m))),beta(:,3,t(plotind(m))),beta(:,2,t(plotind(m)))];
    B=B./sqrt(sum(B.^2));
    [Q,R]=qr(B);
    betaP=Q(:,1:3);
    betaP=betaP.*sign(sum(betaP.*B));
    
    %Project the pseudopopulaions onto these axes
    scores=pagemtimes(betaP',frspseudopop);
    
    %Stratify the pseudopopulations by their position on the confidence axis.   
    E=prctile(squeeze(scores(3,:,t(discind(m)),:)),linspace(0,100,nbins+1),'all')';
    confind=discretize(squeeze(scores(3,:,t(discind(m)),:)),E);
    bincent(m,:)=mean([E(1:end-1);E(2:end)]);
    confind=confind(:);
    groupind=repmat(([1,2,1,2])',Nshuff,1); %keep track of choice
    conforig=repmat(([1,1,2,2])',Nshuff,1); %keep track of actual confidence
    nanlog=isnan(confind);
    
    %Group pseudopopulations by their confidence axis strata. Average within these strata. 
    subs=[repmat(confind(~nanlog),size(frsSubtrial,3),1),repmat(groupind(~nanlog),size(frsSubtrial,3),1),repelem((1:size(frsSubtrial,3))',nnz(~nanlog),1)];
    
    for i=1:3
        vals=permute(scores(i,:,:,:),[2,4,3,1]);
        vals=reshape(permute(vals,[3,1,2]),size(frsSubtrial,3),4*Nshuff);
        vals=vals(:,~nanlog);
        vals=reshape(vals',[],1);
        scorebinsconfside(:,:,:,i,m)=accumarray(subs,vals,[],@(x) mean(x,'omitnan'),NaN);
    end
    
end
%% Plot decoding analyses, Fig 3
eventtimes=(401-preindscorr(1:end)+cumindscorr(1:end-1))'+1-cumindscorr(2);

accdiag=NaN(4,2,cumindscorr(5)-cumindscorr(2));
accdiagfit=NaN(4,2,cumindscorr(5)-cumindscorr(2));
params=NaN(4,2,4);
hdiag=NaN(4,2,cumindscorr(5)-cumindscorr(2));

opts=statset('nlinfit');
opts.MaxIter=1000;
timestd=NaN(4,4);
for m=1:4
    accdiag(m,1,:)=diag(acc(:,:,2,1,m));
    accdiag(m,2,:)=diag(acc(:,:,4,3,m));
    hdiag(m,1,:)=diag(h(:,:,1,m));
    hdiag(m,2,:)=diag(h(:,:,3,m));
    
    %Fit piecewise exponential function to determine when encoding begins
    for i=1:2
        x=((cumindscorr(2)+16):cumindscorr(4))-cumindscorr(2);
        [params(m,i,1:3),~,~,covB]=nlinfit(x,squeeze(accdiag(m,i,x))',@(params,x) piecewiseExp(params,x),[200,0.1,0.2],opts);
        timestd(m,i)=sqrt(covB(1))*norminv(0.975);
        accdiagfit(m,i,x)=piecewiseExp(squeeze(params(m,i,:))',x);
    end
end

%plot the results
betatitles={'Confidence','Outcome','Choice'};
plotind=[1,3];
for m=1:4
    for i=1:2
        ax(m,i)=subplot(8,4,4*(m-1)+i);
        set(gca,'YLim',[0.3 0.9],'fontsize',7)
        [l,~,l3,l4]=plotFR2(squeeze(accdiag(m,i,16:end))',[],0.01,401,[390,preindscorr(3:end)],postindscorr(2:end),0.2,colors(m+3,:),eventnames(2:end),hdiag(m,i,16:end),[0 0 0]);
        plotFR2(squeeze(accdiagfit(m,i,16:end))',[],0.01,401,[390,preindscorr(3:end)],postindscorr(2:end),0.2,[0,0,0],[],[],[]);
        if params(m,i,1)<=(cumindscorr(3)-cumindscorr(2))
            startfit=plot(l3(1).XData(1)+(params(m,i,1)-eventtimes(2))*0.01,piecewiseExp(squeeze(params(m,i,1:3))',params(m,i,1)),'d','color','k','markerfacecolor','k','markersize',5);
        else
            startfit=plot(l3(2).XData(1)+(params(m,i,1)-eventtimes(3))*0.01,piecewiseExp(squeeze(params(m,i,1:3))',params(m,i,1)),'d','color','k','markerfacecolor','k','markersize',5);
        end
        line(get(gca,'XLim'),[0.5 0.5],'linestyle','--','color',[0.5 0.5 0.5]);
        for j=1:3
            l3(j).YData(2)=0.85;
            l4(j).Rotation=0;
            l4(j).Position(2)=0.88;
        end
        if m>1
            delete(l4);
        else
            titl=title(betatitles{plotind(i)},'units','normalized','fontsize',8,'fontweight','bold');
            titl.Position(2)=1.2;
        end
        if m<4
            set(gca,'XTicklabel',[]);
        else
            xlabel('Time (s)');
        end
        if i>1
            set(gca,'YTickLabel',[]);
            if m==1
                text(-0.25,1.22,'B','units','normalized','fontsize',12,'fontweight','bold')
            end
        else
            if m==1
                text(-0.2,1.15,figtitles{m},'units','normalized','fontsize',10,'fontweight','bold')
                text(-0.4,1.22,'A','units','normalized','fontsize',12,'fontweight','bold')
            else
                text(-0.2,1.1,figtitles{m},'units','normalized','fontsize',10,'fontweight','bold')
            end
        end
        if i==1 && m==3
            ylabel('Decoding accuuracy','units','normalized','Position',[-0.25,1.5]);
        end
        xaxis=get(gca,'xaxis');
        xaxis.FontSize=6;
        xaxis.Label.FontSize=8;
        yaxis=get(gca,'xaxis');
        yaxis.FontSize=6;
        yaxis.Label.FontSize=8;
    end
end


%Plot the average cosine similarity to the condition independent axis 200
%ms after movement onset
intmove=squeeze(intalign(eventtimes(3)+20,:,:));
intmovefit=NaN(4,size(intmove,1));

%Fit sigmoid to this average to determine ramp beginning and ramp duration
x=(cumindscorr(3)-cumindscorr(2)+1):(eventtimes(3)+50);
xfit=0:0.01:500;
expfun=@(params,x) params(2)./(exp(-params(3).*(x-params(1)))+1)+params(4);
for m=1:4
[params(m,3,:),~,~,covB]=nlinfit(x,intmove(x,m)',@(params,x) expfun(params,x),[120,1,1,50],opts);
ramptime(m)=4.*log(3)/params(m,3,3);
intmovefit(m,x)=expfun(squeeze(params(m,3,:))',x);
[rootval,ind]=min(abs(expfun(params(m,3,:),xfit)-(params(m,3,4)+params(m,3,2)/10)));
intmovestartval(m)=expfun(params(m,3,:),xfit(ind));
intmovestart(m)=xfit(ind);

%calculate error bars
paramsboot=mvnrnd(squeeze(params(m,3,:)),covB,1000);
startfun=@(x) x(:,1)-2*log(3)./x(:,3); %solution of 10% of dynamic range of sigmoid function

startboot=startfun(paramsboot);
timestd(m,3:4)=prctile(startboot,[2.5,97.5]);
params(m,3,1)=intmovestart(m);
rampfun=@(x) 4*log(3)./x(:,3);
rampboot=rampfun(paramsboot);
ramptimestd(m,1:2)=prctile(rampboot,[2.5,97.5]);
end

for m=1:4
    ax(m,3)=subplot(8,4,(m-1)*4+3);
    set(gca,'YLim',[-0.6 0.6],'fontsize',7)
    [l,~,l3,l4]=plotFR2(intmove(16:end,m)',[],0.01,401,[390,preindscorr(3:end)],postindscorr(2:end),0.2,colors(m+3,:),eventnames(2:end),[],[]);
    lfit=plotFR2(intmovefit(m,16:end),[],0.01,401,[390,preindscorr(3:end)],postindscorr(2:end),0.2,repmat([0,0,0],4,1),[],[],[]);
    line(get(gca,'XLim'),[0 0],'linestyle','--','color',[0.5 0.5 0.5]);
    startfit=plot(lfit(2).XData(1)+(intmovestart(m)-(cumindscorr(3)-cumindscorr(2)+1))*0.01,intmovestartval(m),'d','color','k','markerfacecolor','k','markersize',5);
    for j=1:3
        l4(j).Rotation=0;
        l3(j).YData(2)=0.5;
        l4(j).Rotation=0;
        l4(j).Position(2)=0.5;
    end
    
    if m>1
        delete(l4);
    else
        titl=title({'Baseline';'modulation'});
        text(-0.4,1.22,'C','units','normalized','fontsize',12,'fontweight','bold')
    end
    if m<4
        set(gca,'XTicklabel',[]);
    else
        xlabel('Time (s)');
    end
%     if i>1
%         set(gca,'YTickLabel',[]);
%     end
    if m==3
        ylabel('Cosine similarity to movement period','units','normalized','Position',[-0.25,1.5])
    end
    
    xaxis=get(gca,'xaxis');
    xaxis.FontSize=6;
    xaxis.Label.FontSize=8;
    yaxis=get(gca,'xaxis');
    yaxis.FontSize=6;
    yaxis.Label.FontSize=8;
    
    
end
leg=legend([startfit],["Transition"]);
set(leg,'ItemTokenSize',[5,18],'Position',[0.7 0.9025 0.05 0.0168]);

%Plot a bunch of summary statistics

ax(1,5)=subplot(8,10,[41,51]);
hold on
for m=1:4
    bar(m,mean(accdiag(m,1,162:285),3),0.7,'FaceColor',colors(m+3,:))    
end
line([0,10],[0.5 0.5],'linestyle','--','color',[0.5 0.5 0.5])
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[0.4 0.9],'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0)

ylab=ylabel({'Decoding accuracy'},'Units','normalized');
ylab.FontSize=7;
ylab.Position(1)=-0.7;
text(-1.4,1.1,'E','units','normalized','fontsize',12,'fontweight','bold')

ax(2,5)=subplot(8,10,[42,52]);
hold on
for m=1:4
    bar(m,mean(accdiag(m,2,162:285),3),0.7,'FaceColor',colors(m+3,:))    
end
line([0,10],[0.5 0.5],'linestyle','--','color',[0.5 0.5 0.5])
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[0.4 0.9],...
    'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0,'YTickLabel',[])

ax(3,5)=subplot(8,10,[43,53]);
hold on
b=[];
for m=1:4
    b(m)=bar(m,nnz(diag(h(162:285,162:285,1,m)))./(285-162+1),0.7,'FaceColor',colors(m+3,:));
end
b(5)=bar(100,1,0.15,'FaceColor','none','EdgeColor','none');
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[0 1.2],'YTick',[0 1],'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0)
ylab=ylabel({'Fraction significant'},'Units','normalized');
ylab.FontSize=7;
ylab.Position(1)=-0.5;
text(-1.4,1.1,'F','units','normalized','fontsize',12,'fontweight','bold')

ax(4,5)=subplot(8,10,[44,54]);
hold on
b=[];
for m=1:4
    b(m)=bar(m,nnz(diag(h(162:285,162:285,3,m)))./(285-162+1),0.7,'FaceColor',colors(m+3,:));
end
b(5)=bar(100,1,0.15,'FaceColor','none','EdgeColor','none');
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[0 1.2],...
    'YTick',[0 1],'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0,'YTickLabel',[])

ax(5,5)=subplot(8,10,[45,55]);
hold on
for m=1:4
    if params(m,1,1)<(cumindscorr(3)-cumindscorr(2))
        bar(m,-(401-preindscorr(3))/100,0.7,'FaceColor',colors(m+3,:))
    else
        bar(m,(params(m,1,1)-eventtimes(3))/100,0.7,'FaceColor',colors(m+3,:))
        errorbar(m,(params(m,1,1)-eventtimes(3))/100,timestd(m,1)/100,'.','Capsize',0,'color','k','marker','none','linewidth',1.5)
    end
end
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[-0.8 0.8],'YTick',[-0.5:0.5:0.5],'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0)

ylab=ylabel('Latency (s)','Units','normalized');
ylab.FontSize=7;
ylab.Position(1)=-0.7;
text(-1.4,1.1,'G','units','normalized','fontsize',12,'fontweight','bold')

ax(6,5)=subplot(8,10,[46,56]);
hold on
for m=1:4
    bar(m,(params(m,2,1)-eventtimes(3))/100,0.7,'FaceColor',colors(m+3,:))    
    errorbar(m,(params(m,2,1)-eventtimes(3))/100,timestd(m,2)/100,'.','Capsize',0,'color','k','marker','none','linewidth',1.5)
end
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[-0.8 0.8],...
    'YTick',[-0.5:0.5:0.5],'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0,...
    'YTickLabel',[])


ax(9,5)=subplot(8,10,[49,59]);
hold on
for m=1:4
    bar(m,(params(m,3,1)-eventtimes(3))/100,0.7,'FaceColor',colors(m+3,:))    
    cent=(params(m,3,1)-eventtimes(3))/100;
    errbar=(timestd(m,3:4)-eventtimes(3))/100;
    errorbar(m,cent,cent-errbar(1),errbar(2)-cent,'.','Capsize',0,'color','k','marker','none','linewidth',1.5)
end
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[-0.8 0],'YTick',[-0.5:0.5:0],'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0)
title({'Baseline modulation'},'units','normalized','horizontalalignment','center','fontsize',7);
ylab=ylabel('Latency (s)','Units','normalized');
ylab.FontSize=7;
ylab.Position(1)=-0.7;
text(-1.4,1.1,'I','units','normalized','fontsize',12,'fontweight','bold')


ax(10,5)=subplot(8,10,[50,60]);
hold on
for m=1:4
    bar(m,ramptime(m)/100,0.7,'FaceColor',colors(m+3,:))    
    cent=ramptime(m)/100;
    errbar=ramptimestd(m,:)/100;
    errorbar(m,cent,cent-errbar(1),errbar(2)-cent,'.','Capsize',0,'color','k','marker','none','linewidth',1.5)
end
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[0 1.5],'YTick',0:0.5:1.5,'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0)
ylab=ylabel('Ramp duration (s)');
ylab.FontSize=7;

%Calculate how decoding drops off from the diagonal. This assesses the
%stability of the code. We fit a Gaussian to this to get a time constant.
blockinds=cell(2,1);
blockinds{1}=eventtimes(3)-50:(cumindscorr(4)-cumindscorr(2));
blockinds{2}=(cumindscorr(4)-cumindscorr(2)+1):(eventtimes(4)+50);
cumindsalign=[0,31,62];
accdiagalign=NaN(4,2,cumindsalign(2));
accdiagalignfit=accdiagalign;
fitinds=cell(2,1);

%fit upt to 30 indices before and after
fitinds{1}=0:30;
fitinds{2}=-30:0;
fitx=-0.3:0.01:0.3;
varind=[1,3];

expfun=@(params,x) abs(params(2)).*exp(-x.^2./(max(0,params(1)).^2))+0.5;
opts.MaxIter=1000;
params=NaN(4,2,2,2);
timestd=NaN(4,2,2);
ind=NaN(4,2,2,92);
for k=1:2
    for j=1:2
        for m=1:4
            if ~(m==1 && k==2 && j==2)
            accepoch=acc(blockinds{j},blockinds{j},varind(k)+1,varind(k),m);
            
            %Restrict this analysis to above threshold decoding. The
            %threshold is defined as the mean decoding of periods of
            %significant decoding. Periods with weak decoding have poor
            %estimates of the model, resulting in noisy analysis. 
            
            hepoch=diag(h(blockinds{j},blockinds{j},varind(k),m));
            accdiag=diag(accepoch);
            hepoch=accdiag>mean(accdiag(hepoch));
            if j==1
                hepoch(1:50)=false; %after movement onset only 
            else
                hepoch(end-50:end)=false; %before feedback only
            end
            accepoch=log(accepoch./(1-accepoch)); %logit transform
            maxt=length(blockinds{j});
            accdiagaligniter=NaN(2*maxt-1,maxt);
            for i=1:length(blockinds{j})
                accdiagaligniter((maxt+1-i):(2*maxt-i),i)=accepoch(:,i);
            end
            y=1./(exp(-mean(accdiagaligniter(maxt+fitinds{j},hepoch),2,'omitnan'))+1); %inverse logit transform
            accdiagalign(m,k,(cumindsalign(j)+1):cumindsalign(j+1))=y;
            [params(m,k,j,:),~,~,covB]=nlinfit(fitx(31+fitinds{j}),y',expfun,[0.1,0.5],opts); %fit the gaussian
            timestd(m,k,j)=sqrt(covB(1))*norminv(0.975); %time constant
            accdiagalignfit(m,k,(cumindsalign(j)+1):cumindsalign(j+1))=expfun(params(m,k,j,:),fitx(31+fitinds{j}));
            end
        end
    end
end

ax(7,5)=subplot(8,10,[47,57]);
hold on
xticks=2.5;
for m=1:4
    bar(m,params(m,1,1,1),0.7,'FaceColor',colors(m+3,:))    
    errorbar(m,params(m,1,1,1),timestd(m,1,1),'.','Capsize',0,'color','k','marker','none','linewidth',1.5)
end
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[0,1.5],'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0)
% ti=title('Stability','units','normalized','horizontalalignment','left');
% ti.Position=[0.1 0.9];
ylab=ylabel('Time constant (s)','Units','normalized');
ylab.FontSize=7;
ylab.Position(1)=-0.7;
text(-1.4,1.1,'H','units','normalized','fontsize',12,'fontweight','bold')

ax(8,5)=subplot(8,10,[48,58]);
hold on
for m=1:4
    bar(m,params(m,2,1,1),0.7,'FaceColor',colors(m+3,:))    
    errorbar(m,params(m,2,1,1),timestd(m,2,1),'.','Capsize',0,'color','k','marker','none','linewidth',1.5)
end
set(gca,'tickdir','out','box','off','fontsize',7,'XLim',[0.5 4.5],'YLim',[0,1.5],'XTick',1:4,'XTickLabel',[],'XTicklabelRotation',0,'YTickLabel',[])

blockinds=1:length(frsSubtrial);
cmap=colorcet('L9','N',nbins+1);
ylims=cat(3,[-2 2.5;-2.25,2.25;-1.5,3.25;-4.25,2.25],[-1,1.5;-2,1.5;-0.5 1.5;-1.5 6.5],[-2 2.5;-2.25,2.25;-1.5,2;-4.25,2.25]);
plotind=[3,2];
for j=1
    for m=1:4
        ax(m,4)=subplot(8,4,4*m);
        
        set(gca,'fontsize',7)
        ylim(ylims(m,:,plotind(j)));
        hold on
        [l,~,l3,l4]=plotFR2(squeeze(scorebinsconfside(:,1,21:end,plotind(j),m)),[],0.01,401,[390,preindsconfside(3:end)],postindsconfside(2:end),0.2,cmap,eventnames(2:4),[],[]);
        [ldash,~,l3]=plotFR2(squeeze(scorebinsconfside(:,2,21:end,plotind(j),m)),[],0.01,401,[390,preindsconfside(3:end)],postindsconfside(2:end),0.2,cmap,[],[],[]);
        for i=1:3
            l4(i).Rotation=0;
        end
        for i=1:5
            for k=1:3
                ldash(i,k).LineStyle='--';
            end
        end
        if m==1
            for i=1:3
                l4(i).Position(2)=0.9*(ylims(m,2,j)-ylims(m,1,j))+ylims(m,1,j);
            end
            if plotind(j)==2
                title('Choice axis');
            else
                title({'Confidence';'axis'});
            end
        else
            delete(l4);
        end
        if m==4
            xlabel('Time (s)')
        else
            set(gca,'XTicklabel',[])
        end
        
        
        if m==4
            leg1=legend(flipud(l(1:5,1)),'High','','','','Low');
            leg1.ItemTokenSize=[10,18];
            set(leg1,'ItemTokenSize',[10,18],'box','off','fontsize',5);
            title(leg1,'Confidence');
            leg1.Title.FontSize=6.3;
        elseif m==3
            lleg(1)=plot(1000*ones(2,1),1000*ones(2,1),'color','k','linewidth',1.5);
            lleg(2)=plot(1000*ones(2,1),1000*ones(2,1),'--','color','k','linewidth',1.5);
            leg2=legend(lleg,'Contra','Ipsi');
            set(leg2,'ItemTokenSize',[25,18],'box','off','fontsize',5);
            title(leg2,'Direction');
            leg2.Title.FontSize=6.3;
        end
        if m==1
            text(-0.35,1.22,'D','units','normalized','fontsize',12,'fontweight','bold')
        end
        xaxis=get(gca,'xaxis');
        xaxis.FontSize=6;
        xaxis.Label.FontSize=8;
        if m==3
            ylabel('Arbitrary units','units','normalized','Position',[-0.15,1.5])
        end        
        yaxis=get(gca,'xaxis');
        yaxis.FontSize=6;
        yaxis.Label.FontSize=8;
    end
end

%Plot the cross-temporal decoding analyses for confidence and choice
plotind=[1,3];
cmapint=colorcet('D13');
cmap=cmapint(129:end,:);
for m=1:4
    
    for i=1:2
        ax2d(m,i)=subplot(8,4,24+4*(i-1)+m);
        [l,l3,l4]=plotFR2d(acc(16:end,16:end,plotind(i)+1,plotind(i),m),0.01,401,[390,preindscorr(3:4)],postindscorr(2:4),0.2,cmap,eventnames(2:4),h(16:end,16:end,plotind(i),m));
        caxis([0.5 0.9])
        
        if m==4 && i==2
            c(i)=colorbar('southoutside');
            c(i).Position=[0.8 0.35 0.15 0.01];cd 
            c(i).Label.String='Decoding accuracy';
            c(i).Label.Position(2)=2.2857;
            c(i).Label.FontSize=6;
            c(i).TickDirection='out';
            c(i).Ticks=0.5:0.1:0.9;
        end
       
        if i==1
            title(figtitles{m},'units','normalized','fontsize',8,'fontweight','bold');
        else
            delete(l4(:,2));
        end
                      
        if m==1
            if i==1
                text(-0.25,1.25,betatitles{plotind(i)},'units','normalized','fontsize',8,'fontweight','bold')
                text(-0.5,1.22,'J','units','normalized','fontsize',12,'fontweight','bold')
            else
                text(-0.25,1.067,betatitles{plotind(i)},'units','normalized','fontsize',8,'fontweight','bold')
                text(-0.5,1.22,'K','units','normalized','fontsize',12,'fontweight','bold')
            end
        end
            
        if m<4
            delete(l4(:,1));
        end
        
        if i<2
            set(gca,'XTickLabel',[]);
        end
        if m>1
            set(gca,'YTickLabel',[]);
        end
        if m==1
            ylabel('Train time (s)')
        end
        if i==2
            xlab=xlabel('Test time (s)');
            xlab.Units='normalized';
            xlab.Position=[0.3,-0.17];
        end
       xaxis=get(gca,'xaxis');
       xaxis.FontSize=6;
       xaxis.Label.FontSize=8;
       yaxis=get(gca,'xaxis');
       yaxis.FontSize=6;
       yaxis.Label.FontSize=8;
        
    end
    
end

cumindsbreak=[0,cumsum(postindscorr(2:4)-[390,preindscorr(3:4)]+1)];
for m=1:4
    for i=1:2
        ax(m,i).Position=[0.08+0.21*(i-1),0.89-0.1*(m-1),0.17,0.07];
        breakX(ax(m,i),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.1,0.25]);
    end
    ax(m,3).Position=[0.55,0.89-0.1*(m-1),0.17,0.07];
    breakX(ax(m,3),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.1,0.25]);
%     ax(m,i).Position=[0.8,0.87-0.13*(m-1),0.19,0.11];   
%     for i=1:2
%         ax(m,i+4).Position=[0.55+0.255*(i-1),0.4325-0.125*(m-1),0.19,0.1105];
%     end
end

for i=1:8
    ax(i,5).Position=[0.07+0.06*(i-1)+0.07*floor((i-1)/2),0.39,0.05,0.12];
end
for i=9:10
    ax(i,5).Position=[0.83+0.12*(i-9),0.39,0.05,0.12];
end
cumindsbreak=[0,cumsum(postindscorr(2:4)-[390,preindscorr(3:4)]+1)];
for m=1:2
    ax(m,4).Position=[0.55+0.28,0.89-0.1*(m-1),0.17,0.07];
    breakX(ax(m,4),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.1,0.25]);
end
for m=3:4
    ax(m,4).Position=[0.55+0.28,0.89-0.1*(m-1),0.17,0.07];
    breakX(ax(m,4),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.1,0.25]);
end

for m=1:3
    for i=1:2
        ax2d(m,i).Position=[0.1+0.23*(m-1),0.2-0.15*(i-1),0.2,0.13];
        breakX(ax2d(m,i),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.02,0.25]);
        breakY(ax2d(m,i),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.05,0.2]);
    end
end
drawnow
m=4;
for i=1:2
    ax2d(m,i).Position=[0.1+0.23*(m-1),0.2-0.15*(i-1),0.2,0.13];
    breakX(ax2d(m,i),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.02,0.25]);
    breakY(ax2d(m,i),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.05,0.2]);
end
%%
%%
%Plot the decoding dynamics analsis, Fig S5
eventtimes=(401-preindscorr(1:end)+cumindscorr(1:end-1))'+1-cumindscorr(2);
blockinds=cell(2,1);
blockinds{1}=eventtimes(3)-50:(cumindscorr(4)-cumindscorr(2));
blockinds{2}=(cumindscorr(4)-cumindscorr(2)+1):(eventtimes(4)+50);
fitinds=cell(2,1);
fitinds{1}=31:61;
fitinds{2}=31:-1:1;
fitx=-0.3:0.01:0.3;
varind=[1,3];
betatitles={'Confidence','Choice'};

expfun=@(params,x) abs(params(2)).*exp(-x.^2./(max(0,params(1)).^2))+0.5;
opts=statset('nlinfit');
opts.MaxIter=10000;
params=NaN(4,2,2,2);
timestd=NaN(4,2,2);
ind=NaN(4,2,2,92);
accdiff=NaN(4,2,2,92);
figure
for k=1:2
    for j=1:2
        for m=1:4
            m
            if ~(m==1 && k==2 && j==2)
            subplot(4,4,4*(m-1)+2*(k-1)+j)
            accepoch=acc(blockinds{j},blockinds{j},varind(k)+1,varind(k),m);
            hepoch=diag(h(blockinds{j},blockinds{j},varind(k),m));
            accdiag=diag(accepoch);
            hepoch=accdiag>mean(accdiag(hepoch));
            if j==1
                hepoch(1:50)=false;
            else
                hepoch(end-50:end)=false;
            end
            accepoch=log(accepoch./(1-accepoch));
            maxt=length(blockinds{j});
            accdiagalign=NaN(2*maxt-1,maxt);
            for i=1:length(blockinds{j})
                accdiagalign((maxt+1-i):(2*maxt-i),i)=accepoch(:,i);
            end
            Y=accdiagalign;
            y=1./(exp(-mean(Y(maxt-30:maxt+30,hepoch),2,'omitnan'))+1);
            plot(fitx,y,'linewidth',2,'color',colors(m+3,:))
            hold on
            line([0,0],[0,0.8],'color',[0.5 0.5 0.5]);
            [params(m,k,j,:),~,~,covB]=nlinfit(0:0.01:0.3,y(fitinds{j})',expfun,[0.1,0.5],opts);
            timestd(m,k,j)=sqrt(covB(1))*norminv(0.975);
            plot(fitx(fitinds{j}),expfun(params(m,k,j,:),0:0.01:0.3),'linewidth',1,'color','k')
            if params(m,k,j,1)<=1
                text(0.8,0.9,['\sigma = ',num2str(params(m,k,j,1),'%.02f'),' s'],'units','normalized','horizontalalignment','center','fontsize',8);
            else
                text(0.8,0.9,['\sigma > 1 s'],'units','normalized','horizontalalignment','center','fontsize',8);
            end
            set(gca,'tickdir','out','box','off','XLim',[-0.3 0.3],'YLim',[0.5 0.85]);
            if k==1 && j==1
                
                ylabel('Decoding accuracy')

                text(-0.2,1.15,figtitles{m},'units','normalized','horizontalalignment','left','fontsize',12,'fontweight','bold')
            else
                set(gca,'YTickLabel',[]);
            end
            if m<4
                set(gca,'XTickLabel',[]);
            end
            if m==4 && k==1 && j==2
                xlabel({'Time from max decoding (s)'})
            end
            if m==1
                lab=title(eventnames{j+2},'units','normalized');
                lab.Position(2)=0.9;
                if j==1
                    text(1.1,1.1,betatitles{k},'units','normalized','horizontalalignment','center','fontsize',10,'fontweight','bold');
                end
            elseif m==2
                text(-0.25,2.75,letters(2*(k-1)+j),'units','normalized','horizontalalignment','center','fontsize',16,'fontweight','bold');
            end
            end
            set(gca,'FontSize',7);
        end
    end
end
%%
%%
%Plot the cross-variable decoding analyses, Fig S6
betatitles={'Intercept','Confidence','Outcome','Choice'};
plotind=[1,1;1,3;2,3;4,1;0,0];
figure
cmap=colorcet('D13');
letters=char(65:90);
for m=1:4
    
    for i=1:4
        ax(m,i)=subplot(4,4,m+(i-1)*4);
        if plotind(i,2)~=0
            [l,l3,l4]=plotFR2d(acc(16:end,16:end,plotind(i,1),plotind(i,2),m),0.01,401,[390,preindscorr(3:4)],postindscorr(2:4),0.2,cmap,eventnames(2:4));
        else
            [l,l3,l4]=plotFR2d(confacc_abschoice(16:end,16:end,m),0.01,401,[390,preindscorr(3:4)],postindscorr(2:4),0.2,cmap,eventnames(2:4));
        end
        caxis([0.1 0.9])

        if m==1
            text(-1.3,1.1,{['Train ',betatitles{plotind(i,1)},','];['Test ',betatitles{plotind(i,2)+1}]},'units','normalized','fontsize',8,'horizontalalignment','left')

        end
        if m==4 && i==1
            set(gca,'YTickLabel',[]);
            c(i)=colorbar('southoutside');
            c(i).Position=[0.44 0.05 0.15 0.01];
            c(i).Label.String='Decoding accuracy';
            c(i).Label.FontSize=6;
            c(i).Ticks=[0.1 0.5 0.9];
        end
        
        if i==1
            arealab=title(figtitles{m},'Units','normalized','fontsize',8,'fontweight','normal');
            arealab.Position(2)=1.12;
            if i==1
                text(-0.13,1.25,letters(m),'fontsize',10,'fontweight','bold','units','normalized');
            end
        else
            text(-0.13,1.1,letters(m+(i-1)*4),'fontsize',10,'fontweight','bold','units','normalized');
        end
        if m==1 && i==1
            for k=1:3
                l4(k,2).FontSize=6;
                l4(k,2).Position(2)=-0.5;
            end
            
        else
            delete(l4(:,2));
        end
        
        if m==4 && i==1
            for k=1:3
                l4(k,1).FontSize=6;
            end
        else
            delete(l4(:,1));
        end
        
        if m==1 && i==4
            xlabel('Test time (s)','FontSize',6)
            ylabel('Train time (s)','FontSize',6)
            xaxis=get(gca,'XAxis');
            curlabels=xaxis.TickLabels;
            xaxis.TickLabels(~ismember(string(curlabels),["0","0.8"]))=curlabels(2);
            xaxis.TickLabelRotation=0;
            
            yaxis=get(gca,'YAxis');
            curlabels=yaxis.TickLabels;
            yaxis.TickLabels(~ismember(string(curlabels),["0","0.8"]))=curlabels(2);
        else
           set(gca,'YTickLabel',[]);
           set(gca,'XTickLabel',[]);
        end
        
    end
    
end
cumindsbreak=[0,cumsum(postindscorr(2:4)-[390,preindscorr(3:4)]+1)];
for m=1:4
    for i=1:4
        ax(m,i).Position(2)=ax(m,i).Position(2)+0.0125;
        ax(m,i).Position(1)=ax(m,i).Position(1)+0.085;
        breakX(ax(m,i),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.02,0.25]);
        breakY(ax(m,i),0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.05,0.2]);
    end
end
%% State space trajectories along intercept and choice axes, Fig S7
figure
ylims=cat(3,[-2 2.5;-2.25,2.25;-1.5,3.25;-3.25,4.5],[-1,1.5;-2,1.5;-1 1;-2 6],[-2 2.5;-2.25,2.25;-1.5,2;-4.25,2.25]);
% blockinds=((cumindscorr(4)+1):cumindscorr(5))-cumindscorr(2);
blockinds=1:length(frsSubtrial);
ylabels={'Confidence','Confidence','Side'};
cumindsbreak=cumindsconfside(2:end)-cumindsconfside(2);
cmap=colorcet('L9','N',nbins+1);
for m=1:4
    for j=1:2
        subplot(4,2,(m-1)*2+j)
        set(gca,'fontsize',7)
        ylim(ylims(m,:,j));
        hold on
        [l,~,l3,l4]=plotFR2(squeeze(scorebinsconfside(:,1,blockinds,j,m)),[],0.01,401,preindsconfside(2:4),postindsconfside(2:4),0.2,cmap,eventnames(2:4),[],[]);
        [ldash,~,l3]=plotFR2(squeeze(scorebinsconfside(:,2,blockinds,j,m)),[],0.01,401,preindsconfside(2:4),postindsconfside(2:4),0.2,cmap,[],[],[]);
        for i=1:3
            l4(i).Rotation=0;
        end
        for i=1:5
            for k=1:3
                ldash(i,k).LineStyle='--';
            end
        end
        if m==1
            for i=1:3
                l4(i).Position(2)=0.9*(ylims(m,2,j)-ylims(m,1,j))+ylims(m,1,j);
            end
        else
            delete(l4);
        end
        
        if j==1
        text(-0.1,1.1,figtitles{m},'Units','normalized','fontweight','bold','fontsize',10)
        if m==3
            leg1=legend(flipud(l(1:5,1)),'High','','','','Low');
            leg1.ItemTokenSize=[10,18];
            set(leg1,'ItemTokenSize',[10,18],'box','off');
            title(leg1,'Confidence');
        elseif m==4
                lleg(1)=plot(1000*ones(2,1),1000*ones(2,1),'color','k','linewidth',1.5);
                lleg(2)=plot(1000*ones(2,1),1000*ones(2,1),'--','color','k','linewidth',1.5);
                leg2=legend(lleg,'Contra','Ipsi');
                set(leg2,'ItemTokenSize',[25,18],'box','off');
                title(leg2,'Direction');
        end
        end
        if m<4
            set(gca,'XTicklabel',[])
        else
            xlabel('Time (s)')
        end
        if m==1
            if j==1
                title('Baseline modulation axis')
                text(-0.25,1.22,'A','units','normalized','fontweight','bold','fontsize',16)
            else
                title('Choice axis')
                text(-0.2,1.22,'B','units','normalized','fontweight','bold','fontsize',16)
            end
        end
        ylabel('Arbitrary units')
        breakX(gca,0:0.01:(cumindsbreak(end-1)*0.01),cumindsbreak,0.2,[0.02,0.25]);
    end
end
%%
%%
%%
% Later we will determine how well the confidence axis is a surrogate for
% confidence itself. To do this we need to generate chronometric and
% psychometric functions across participants, which requires standardizing
% trial difficulty (stimulus strength). Here we combine stimulus strengths
% within each subject which have similar accuracies until there are 3
% stimulus strength: random, hard, easy.
for i=1:length(blocks)
    pathao=blocks(i).pathao;
    [~,pathao]=fileparts(pathao);
    blocklead(i)=string(pathao);
end
[~,cellblock]=ismember(string(leadmappingAll.PathAO),blocklead);


maxposcohs=2;
for i=1:length(blocks)
    rt=blocks(i).tev1_trials(:,10)-blocks(i).tev1_trials(:,4);
    responded=blocks(i).trial.responded & blocks(i).trial.confidenceTrial & ~isnan(rt);
    coh=blocks(i).trial.coh(responded);
    correct=blocks(i).trial.correct(responded);
    rt=rt(responded);
    rt=(rt-mean(rt,'omitnan'))./std(rt,'omitnan');
    cohs=unique(coh);
    poscohs=cohs(cohs>0);
    ct=0;
    while length(poscohs)>maxposcohs
       
        trialacc=arrayfun(@(x) nnz(correct(coh==x))./nnz(coh==x),poscohs);
        [~,ind]=min(diff(trialacc));
        newInd=ind+1;
       
        coh(coh==poscohs(ind))=poscohs(newInd);
        cohs=unique(coh);
        poscohs=cohs(cohs>0);
        ct=ct+1;
    end
    for j=1:length(poscohs)
        coh(coh==poscohs(j))=j;
    end
    cohCommon{i}=NaN(length(responded),1);
    cohCommon{i}(responded)=coh;
    
    rtCommon{i}=NaN(length(responded),1);
    rtCommon{i}(responded)=rt;
end
trialmetrics.blocks.cohCommon=cohCommon';
trialmetrics.blocks.rtCommon=rtCommon';
[~,neuronlead]=find(string(leadmappingAll.PathAO(1:63))==blocklead);
trialmetrics.neurons.cohCommon=cohCommon(neuronlead)';
trialmetrics.neurons.rtCommon=rtCommon(neuronlead)';
%%
%firing rates by confidence, correct, choice
typeComps{1,1}={arrayfun(@(y) neurons(2,y).behavior.trial.responded,1:size(neurons,2),'uniformoutput',false)',...
    reachTrials',arrayfun(@(y) neurons(2,y).behavior.trial.confidence,1:size(neurons,2),'uniformoutput',false)',...
    arrayfun(@(y) neurons(2,y).behavior.trial.correct,1:size(neurons,2),'uniformoutput',false)',...
    arrayfun(@(y) neurons(2,y).behavior.trial.response,1:size(neurons,2),'uniformoutput',false)'};

typeComps{1,2}={arrayfun(@(y) blocks(y).trial.responded,1:length(blocks),'uniformoutput',false)',...
    reachTrialsEsa',arrayfun(@(y) blocks(y).trial.confidence,1:length(blocks),'uniformoutput',false)',...
    arrayfun(@(y) blocks(y).trial.correct,1:length(blocks),'uniformoutput',false)',...
    arrayfun(@(y) blocks(y).trial.response,1:length(blocks),'uniformoutput',false)'};

types{1,1}=...
           [1,0,1,1,1;
            1,0,1,0,1;
            1,0,2,1,1;
            1,0,2,0,1;
            1,0,1,1,2;
            1,0,1,0,2;
            1,0,2,1,2;
            1,0,2,0,2];
            
types{1,2}=...
           [1,0,1,1,1;
            1,0,1,0,1;
            1,0,2,1,1;
            1,0,2,0,1;
            1,0,1,1,2;
            1,0,1,0,2;
            1,0,2,1,2;
            1,0,2,0,2];
        
[frscorrside,frscorrsidetrial,trialnumcorrside,~,preindscorr,postindscorr,pretimescorr,posttimescorr,cumindscorr,typescorrside,~,~,trialinfocorrside]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,[],[],[],mu,stdev);
side=cellfun(@(x) strcmp(x(1),'L'), leadmappingAll.PathAO)+1; %for each neuron, 1 for right, 2 for left
frscorrside(side==1,:,:)=frscorrside(side==1,[5:8,1:4],:);
frscorrsidetrial(side==1,:,:,:)=frscorrsidetrial(side==1,[5:8,1:4],:,:);
trialinfocorrside(side==1,:,:,:)=trialinfocorrside(side==1,[5:8,1:4],:,:);
trialside=trialinfocorrside(:,:,:,7);
trialside(side==1,:,:)=-2*(trialside(side==1,:,:)-1.5);
trialside(side==2,:,:)=2*(trialside(side==2,:,:)-1.5);
trialinfocorrside(:,:,:,7)=trialside;
trialinfocorrside(:,:,:,6)=2*(trialinfocorrside(:,:,:,6)-0.5);
trialinfocorrside(:,:,:,5)=2*(trialinfocorrside(:,:,:,5)-1.5);
%contra in row 1, ipsi in row 2

eventtimes=(401-preindscorr(1:end)+cumindscorr(1:end-1))'+1;
frscorrside=frscorrside(:,:,cumindscorr(2)+1:end);
frscorrsidetrial=frscorrsidetrial(:,:,cumindscorr(2)+1:end,:);
trialnumcorrside=sum(any(~isnan(frscorrsidetrial),3),4);
trialinfocorrside(repmat(squeeze(all(isnan(frscorrsidetrial),3)),1,1,1,7))=NaN;

%firing rates by confidence, correct
types{1,1}=...
           [1,0,1,1,NaN;
            1,0,1,0,NaN;
            1,0,2,1,NaN;
            1,0,2,0,NaN];
        
types{1,2}=...
           [1,0,1,1,NaN;
            1,0,1,0,NaN;
            1,0,2,1,NaN;
            1,0,2,0,NaN];
        
[frscorr,frscorrtrial,trialnumcorr,~,~,~,~,~,~,typescorr,~,~,trialinfocorr]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,pretimescorr,posttimescorr,[],mu,stdev);
side=cellfun(@(x) strcmp(x(1),'L'), leadmappingAll.PathAO)+1; %for each neuron, 1 for right, 2 for left
trialside=trialinfocorr(:,:,:,7);
trialside(side==1,:,:)=-2*(trialside(side==1,:,:)-1.5);
trialside(side==2,:,:)=2*(trialside(side==2,:,:)-1.5);
trialinfocorr(:,:,:,7)=trialside;
trialinfocorr(:,:,:,6)=2*(trialinfocorr(:,:,:,6)-0.5);
trialinfocorr(:,:,:,5)=2*(trialinfocorr(:,:,:,5)-1.5);
%contra in row 1, ipsi in row 2

frscorr=frscorr(:,:,cumindscorr(2)+1:end);
frscorrtrial=frscorrtrial(:,:,cumindscorr(2)+1:end,:);
trialnumcorr=sum(any(~isnan(frscorrtrial),3),4);
trialinfocorr(repmat(squeeze(all(isnan(frscorrtrial),3)),1,1,1,7))=NaN;

%firing rates by confidence, correct, stimulus strength
typeComps{1,1}={arrayfun(@(y) neurons(2,y).behavior.trial.responded,1:size(neurons,2),'uniformoutput',false)',...
    reachTrials',arrayfun(@(y) neurons(2,y).behavior.trial.correct,1:size(neurons,2),'uniformoutput',false)',...    
    trialmetrics.neurons.cohCommon,trialmetrics.neurons.rtCommon};

typeComps{1,2}={arrayfun(@(y) blocks(y).trial.responded,1:length(blocks),'uniformoutput',false)',...
    reachTrialsEsa',arrayfun(@(y) blocks(y).trial.correct,1:length(blocks),'uniformoutput',false)',...
    trialmetrics.blocks.cohCommon,trialmetrics.blocks.rtCommon};

types{1,1}=...
           [1,0,1,1,NaN;
            1,0,0,1,NaN;
            1,0,1,2,NaN;
            1,0,0,2,NaN];
            
types{1,2}=...
           [1,0,1,1;
            1,0,0,1;
            1,0,1,2;
            1,0,0,2];
         
[frsdiff,frsdifftrial,trialnumdiff,~,~,~,~,~,~,typescorr,~,~,trialinfodiff]=extractFRESA(neurons,blocks,types(1,:),typeComps(1,:),pathalign,leadmapping,pretimescorr,posttimescorr,[],mu,stdev);
frsdiff=frsdiff(:,:,cumindscorr(2)+1:end);
frsdifftrial=frsdifftrial(:,:,cumindscorr(2)+1:end,:);
%%

%Calculate how firing rates evolve in state space after feedback. Do this
%separately for trials by confidence level (determined by the confidence
%axis) and trial outcome.

scorebinscorr=NaN(nbins,2,2,cumindscorr(end)-cumindscorr(4),2,4);
scorebinsstdcorr=NaN(nbins,2,2,cumindscorr(end)-cumindscorr(4),2,4,2);

scorebinscorr2=NaN(2,cumindscorr(end)-cumindscorr(4),2,4);
scorebinsstd2=NaN(2,cumindscorr(end)-cumindscorr(4),2,4,2);
rconfoutcome=NaN(cumindscorr(end)-cumindscorr(4),2,4);


nbins=5;
cmap=colorcet('L9','N',nbins+1);
errconfscore=NaN(nbins,2,2,cumindscorr(end)-cumindscorr(2),4);
errconfscoreprc=errconfscore;
confscore=errconfscore;
confN=errconfscore;
Nshuff=1000;
maxIter=1000;
iterblocks=0:maxIter:Nshuff;
iterblocks(end)=Nshuff;

bincent=NaN(4,nbins);
t=17:20:157;
discind=[1,1,1,1]; %discretize the confidence level before feedback
plotind=[6,6,6,6]; %plot the position along the feedback axis after feedback

for m=1:4
    if m==2
        %In STN recordings there are not enough incorrect trials to split
        %them further by choice. Use the confidence/outcome array instead
        %of the confidence/outcome/choice array.
        subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumcorr<2,2);
        
        nUnits=nnz(subSamp);
        trialnumSub=trialnumcorr(subSamp,:);
        frsSubtrial=frscorrtrial(subSamp,:,(cumindscorr(4)-cumindscorr(2)+1):end,:);
        frsSub=mean(frsSubtrial,4,'omitnan');
        trialsideSub=trialside(subSamp,:,:);
        [~,~,ic]=unique(leadmappingAll.PathAO(subSamp),'stable');
        
        beta=regfr(frsSubtrial,[1,1,1,1,;-1,-1,1,1;-1,1,-1,1]',trialsideSub);
        
        
        frspseudopop=NaN(nUnits,4,size(frsSubtrial,3),Nshuff);
        trialinfo_pseudopop=NaN(nUnits,4,Nshuff);
        for i=1:(length(iterblocks)-1)
            niter=iterblocks(i+1)-iterblocks(i);
            [frspseudopop(:,:,:,(iterblocks(i)+1):iterblocks(i+1)),trialinfo_iter]=splitTrials(frsSubtrial,trialinfocorr(subSamp,:,:,:),niter,ic,trialnumSub);
            trialinfo_pseudopop(:,:,(iterblocks(i)+1):iterblocks(i+1))=trialinfo_iter(:,:,:,7);
        end
    else
        %Use the confidence/outcome/choice array in the rest of the data
        %to better match trials when creating pseudopopulations.
        subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumcorrside<2,2);
        
        nUnits=nnz(subSamp);
        trialnumSub=trialnumcorrside(subSamp,:);
        frsSubtrial=frscorrsidetrial(subSamp,:,(cumindscorr(4)-cumindscorr(2)+1):end,:);
        frsSub=mean(frsSubtrial,4,'omitnan');
        [~,~,ic]=unique(leadmappingAll.PathAO(subSamp),'stable');
        
        beta=regfr(frsSubtrial,[1,1,1,1,1,1,1,1,;-1,-1,1,1,-1,-1,1,1;-1,1,-1,1,-1,1,-1,1;-1,-1,-1,-1,1,1,1,1]',[]);
        
        
        frspseudopop=NaN(nUnits,8,size(frsSubtrial,3),Nshuff);
        trialinfo_pseudopop=NaN(nUnits,8,Nshuff);
        for i=1:(length(iterblocks)-1)
            niter=iterblocks(i+1)-iterblocks(i);
            [frspseudopop(:,:,:,(iterblocks(i)+1):iterblocks(i+1)),trialinfo_iter]=splitTrials(frsSubtrial,trialinfocorrside(subSamp,:,:,:),niter,ic,trialnumSub);
            trialinfo_pseudopop(:,:,(iterblocks(i)+1):iterblocks(i+1))=trialinfo_iter(:,:,:,7);
        end
    end
    Xc=frspseudopop;

    %Orthogonalize the axes
    B=[beta(:,2,t(discind(m))),beta(:,3,t(plotind(m)))];
    B=B./sqrt(sum(B.^2));
    [Q,R]=qr(B);
    betaP=Q(:,1:2);
    betaP=betaP.*sign(sum(betaP.*B));
    
    %Project onto the axes
    scores=pagemtimes(betaP',Xc);
    
    %Stratify by confidence level
    E=prctile(squeeze(scores(1,:,t(discind(m)),:)),linspace(0,100,nbins+1),'all')';
    confind=discretize(squeeze(scores(1,:,t(discind(m)),:)),E);
    bincent(m,:)=mean([E(1:end-1);E(2:end)]);
    confind=confind(:);
    
    %For thalamus, we will also display chronometric and psychometric functions based on the confidnece axis (Fig S8) 
    if m==4
        frsdiffSubtrial=frsdifftrial(subSamp,:,(cumindscorr(4)-cumindscorr(2)+1):end,:);
        [frspseudopop,trialinfodiff_iter]=splitTrials(frsdiffSubtrial,trialinfodiff(subSamp,:,:,:),Nshuff,ic,trialnumdiff(subSamp,:));
        Xc=frspseudopop;
        scoresdiff=pagemtimes(betaP',Xc);
        confinddiff=discretize(squeeze(scoresdiff(1,:,t(discind(m)),:)),E);
        confinddiff=confinddiff(:);
        
        rtdiff=squeeze(mean(trialinfodiff_iter(:,:,:,7),1));
        rtdiff=rtdiff(:);
    end
    
    %For STN and thalamus, we will calculate the correlation the location
    %of firing rates along the confidence and outcome axes
    if m==2
        groupind=repmat(([1,2,1,2])',Nshuff,1);
        nanlog=isnan(confind);
        
        subs=[repmat(confind(~nanlog),size(frsSubtrial,3),1),repmat(groupind(~nanlog),size(frsSubtrial,3),1),repelem((1:size(frsSubtrial,3))',nnz(~nanlog),1)];
    
        for i=1:size(scores,3)
            x=scores(1,1:2:3,t(discind(m)),:);
            y=scores(2,1:2:3,i,:);
            rconfoutcome(i,1,m)=corr(x(~isnan(x) & ~isnan(y)),y(~isnan(x) & ~isnan(y)));
            x=scores(1,2:2:4,t(discind(m)),:);
            y=scores(2,2:2:4,i,:);
            rconfoutcome(i,2,m)=corr(x(~isnan(x) & ~isnan(y)),y(~isnan(x) & ~isnan(y)));
        end
    else
        groupind=repmat(([1,2,1,2,1,2,1,2])',Nshuff,1);
        sideind=repmat(([1,1,1,1,2,2,2,2])',Nshuff,1);
        nanlog=isnan(confind);
        
        subs=[repmat(confind(~nanlog),size(frsSubtrial,3),1),repmat(groupind(~nanlog),size(frsSubtrial,3),1),repelem((1:size(frsSubtrial,3))',nnz(~nanlog),1)];
    
        for i=1:size(scores,3)
            x=scores(1,1:2:7,t(discind(m)),:);
            y=scores(2,1:2:7,i,:);
            rconfoutcome(i,1,m)=corr(x(~isnan(x) & ~isnan(y)),y(~isnan(x) & ~isnan(y)));
            x=scores(1,2:2:8,t(discind(m)),:);
            y=scores(2,2:2:8,i,:);
            rconfoutcome(i,2,m)=corr(x(~isnan(x) & ~isnan(y)),y(~isnan(x) & ~isnan(y)));
        end
    end
    for i=1:2
        vals=permute(scores(i,:,:,:),[2,4,3,1]);
        if m==2
            vals=reshape(permute(vals,[3,1,2]),size(frsSubtrial,3),4*Nshuff);
        else
            vals=reshape(permute(vals,[3,1,2]),size(frsSubtrial,3),8*Nshuff);
        end
        vals=vals(:,~nanlog);
        vals=reshape(vals',[],1);
        
            scorebinscorr(:,:,1,:,i,m)=accumarray(subs,vals,[],@(x) mean(x,'omitnan'),NaN);
            scorebinscorr(:,:,2,:,i,m)=accumarray(subs,vals,[],@(x) mean(x,'omitnan'),NaN);
            scorebinscorr2(:,:,i,m)=accumarray(subs(:,2:end),vals,[],@(x) mean(x,'omitnan'),NaN);
            scorebinsstd2(:,:,i,m,1)=accumarray(subs(:,2:end),vals,[],@(x) prctile(x,25),NaN);
            scorebinsstd2(:,:,i,m,2)=accumarray(subs(:,2:end),vals,[],@(x) prctile(x,75),NaN);
            
            scorebinsstdcorr(:,:,1,:,i,m,1)=accumarray(subs,vals,[],@(x) prctile(x,25),NaN);
            scorebinsstdcorr(:,:,1,:,i,m,2)=accumarray(subs,vals,[],@(x) prctile(x,75),NaN);
            
    end
    if m==4
        conforig=repmat(([1,1,2,2,1,1,2,2,])',Nshuff,1);
        confN=accumarray([confind,conforig],ones(length(confind),1),[],@(x) sum(x),0);
        confclass=accumarray(confind,conforig==2,[],@(x) mean(x,'omitnan'),NaN);
        
        nanlog=isnan(confinddiff);
        groupind=repmat(([1,2,1,2])',Nshuff,1);
        diffind=repmat(([1,1,2,2])',Nshuff,1);
        subs=[confinddiff(~nanlog),diffind(~nanlog),groupind(~nanlog)];
        confdiffN=accumarray(subs,ones(length(subs),1),[],@(x) sum(x),0);
        
        rtdiffav=accumarray(subs(:,[1,2]),rtdiff(~nanlog),[],@(x) mean(x),NaN);
        rtdiffstd=accumarray(subs(:,[1,2]),rtdiff(~nanlog),[],@(x) std(x),NaN);
        rtdiffn=accumarray(subs(:,[1,2]),ones(length(subs),1),[],@(x) sum(x),NaN);
        
    end
    
    
end
%% Fig S8
ax(1)=subplot(1,3,1);
hold on
[conffrac,conferror]=binofit(confN(:,2),sum(confN,2));
plot(bincent(m,:),confclass,'-o','linewidth',1.2,'MarkerSize',5,'color','k')
errorbar(bincent(m,:),conffrac,conffrac-conferror(:,1),conferror(:,2)-conffrac,'.','capsize',0,'linewidth',1.2,'marker','none','color','k');
set(gca,'tickdir','out','box','off','XLim',[-5 3],'fontsize',8)
ylabel('Fraction high confidence selected');
xlabel('Confidence score')
text(-0.4,1.05,'A','units','normalized','fontsize',16','fontweight','bold');

ax(2)=subplot(1,3,2);
hold on
for i=1:2
[conffrac,conferror]=binofit(confdiffN(:,i,1),sum(confdiffN(:,i,:),3));
plot(bincent(m,:),conffrac,'-o','linewidth',1.2,'MarkerSize',5,'color',colors(4+i,:));
errorbar(bincent(m,:),conffrac,conffrac-conferror(:,1),conferror(:,2)-conffrac,'.','capsize',0,'linewidth',1.2,'marker','none','color','k');
end
set(gca,'tickdir','out','box','off','XLim',[-5 3],'fontsize',8)
ylabel('Fraction correct')
xlabel('Confidence score')
text(-0.4,1.05,'B','units','normalized','fontsize',16','fontweight','bold');

ax(3)=subplot(1,3,3);
hold on
l=[];
for i=1:2
l(i)=plot(bincent(m,:),rtdiffav(:,i),'marker','o','linewidth',1.2,'MarkerSize',5,'color',colors(4+i,:));
errorbar(bincent(m,:),rtdiffav(:,i),rtdiffstd(:,i)./sqrt(rtdiffn(:,i)),'.','color','k','capsize',0,'marker','none','linewidth',1.2);
end
set(gca,'tickdir','out','box','off','XLim',[-5 3],'fontsize',8)
leg=legend(l,'Hard','Easy');
set(leg,'ItemTokenSize',[10,18]);
ylabel('Reaction time (z-score)')
xlabel('Confidence score')
text(-0.4,1.05,'C','units','normalized','fontsize',16','fontweight','bold');

for i=1:3
    ax(i).Position=[0.1+(i-1)*0.33,0.12,0.2,0.8];
end
%%
%Fit some logistic functions to determine the onset of outcome decoding and
%the reversal of correlation between confidence and outcome
expfun=@(params,x) params(2)./(exp(-params(3).*(x-params(1)))+1)+params(4);
scorediff=squeeze(diff(scorebinscorr2(:,:,2,:)));
[~,maxdiff]=max(scorediff);
paramscorr=NaN(4,4);
paramsrconfoutcome=NaN(4,4);
for m=[2,4]
    [paramscorr(m,:),~,~,covB]=nlinfit(1:maxdiff(m),scorediff(1:maxdiff(m),m)',@(params,x) expfun(params,x),[120,1,1,0],opts);
    paramsboot=mvnrnd(squeeze(paramscorr(m,:)),covB,1000);
    startfun=@(x) x(:,1)-2*log(3)./x(:,3); %solution of 10% of dynamic range of sigmoid function
    startboot=startfun(paramsboot);
    prctile(startboot,[2.5,97.5])
end
startcorr=paramscorr(:,1)-2*log(3)./paramscorr(:,3);

for m=[2,4]
    [paramsrconfoutcome(m,:),~,~,covB]=nlinfit(round(startcorr(m)):size(scorediff,1),diff(rconfoutcome(round(startcorr(m)):size(scorediff,1),:,m),[],2)',@(params,x) expfun(params,x),[120,1,1,0],opts);
    paramsboot=mvnrnd(squeeze(paramsrconfoutcome(m,:)),covB,1000);
    startfun=@(x) x(:,1)-2*log(3)./x(:,3); %solution of 10% of dynamic range of sigmoid function
    startboot=startfun(paramsboot);
    prctile(startboot,[2.5,97.5])
end
startrpe=paramsrconfoutcome(:,1)-2*log(3)./paramsrconfoutcome(:,3);
%% Fig 4
accdiag=NaN(4,3,cumindscorr(5)-cumindscorr(4));
hdiag=NaN(4,3,cumindscorr(5)-cumindscorr(4));

opts=statset('nlinfit');
opts.MaxIter=1000;
timestd=NaN(4,4);
blockinds=((cumindscorr(4)+1):cumindscorr(5))-cumindscorr(2);
for m=1:4
    accdiag(m,1,:)=diag(acc(blockinds,blockinds,3,2,m));
    accdiag(m,2,:)=diag(acc(blockinds,blockinds,2,2,m));
%     accdiag(m,2,:)=abs(acc(285,blockinds,2,2,m)-0.5)+0.5;
%     accdiag(m,3,:)=abs(acc(345,blockinds,2,2,m)-0.5)+0.5;
%     accdiag(m,4,:)=abs(acc(375,blockinds,2,2,m)-0.5)+0.5;
    hdiag(m,1,:)=diag(h(blockinds,blockinds,2,m));   
end
hdiag(hdiag~=1)=NaN;

scorebinscorr(:,:,:,1:56,:,:)=NaN;
scorebinscorr2(:,1:56,:,:)=NaN;
scorebinsstd2(:,1:56,:,:,:)=NaN;
scorebinsstdcorr(:,:,:,1:56,:,:,:)=NaN;
rconfoutcome(1:56,:,:)=NaN;
accdiag(:,:,1:56)=NaN;
hdiag(:,:,1:56)=NaN;
for m=1:4
        ax(m,1)=subplot(4,5,5*(m-1)+1);
        set(gca,'YLim',[0.35 0.9],'fontsize',7,'YTick',[0.5,0.7,0.9])
        [l,~,l3]=plotFR2(squeeze(accdiag(m,1,57:end))',[],0.01,401,401,postindscorr(4:end),0.2,colors,[],hdiag(m,1,57:end),[0,0,0]);
        delete(l3);
        [l2,~,l3]=plotFR2(squeeze(accdiag(m,2,57:end))',[],0.01,401,401,postindscorr(4:end),0.2,colors(2:3,:),[],[],[]);
        delete(l3);
         l.LineWidth=1;
         l2.LineWidth=1;
        if ismember(m,[2,4])
            startfit=plot((round(startcorr(m))-57)*0.01,accdiag(m,1,round(startcorr(m))),'d','color','k','markerfacecolor','k','markersize',5);
        end
        line(get(gca,'XLim'),[0.5 0.5],'linestyle','--','color',[0.5 0.5 0.5]);
        
        if m==4
            leg=legend([l,l2'],'Outcome axis','Confidence axis');
            set(leg,'ItemTokenSize',[10,18])
        end
        if m==1
            text(0.1,1.05,figtitles{m},'units','normalized','fontsize',10,'fontweight','bold')
            text(-0.8,0.99,'A','units','normalized','fontsize',10,'fontweight','bold')
        else
            text(0.1,1.1,figtitles{m},'units','normalized','fontsize',10,'fontweight','bold')
        end
        if m==2
            ylabel('Outcome decoding accuuracy')
        end
        xaxis=get(gca,'xaxis');
        xaxis.FontSize=6;
        xaxis.Label.FontSize=7;
        yaxis=get(gca,'xaxis');
        yaxis.FontSize=6;
        yaxis.Label.FontSize=7;
        xlim([0,1]);
        set(gca,'XTick',0:0.25:1);
        if m<4
            set(gca,'XTickLabel',[]);
        else
            set(gca,'XTickLabel',[{'0'},{''},{'0.5'},{''},{'1'}]');
        end
end

ylims=cat(3,[-2,1.5;-1.25,3;-1.1 2;-3 1.5],[-1.25 1.5;-1,4;-0.35,1.25;-2,4.5]);
% blockinds=((cumindscorr(4)+1):cumindscorr(5))-cumindscorr(2);
blockinds=57:length(frsSubtrial);
ylabels={'Confidence','Confidence','Side'};
plotind=[2,1];
for m=1:4
    for j=1:2
        ax(m,2+(j-1)*3)=subplot(4,5,(m-1)*5+(j-1)*3+2);
        set(gca,'fontsize',7)
        ylim(ylims(m,:,plotind(j)));
        hold on
        [l,~,l3]=plotFR2(squeeze(scorebinscorr(:,1,2,blockinds,plotind(j),m)),[],0.01,401,401,postindscorr(4),0.2,cmap,[],[],[]);
        delete(l3);
        [ldash,~,l3]=plotFR2(squeeze(scorebinscorr(:,2,2,blockinds,plotind(j),m)),[],0.01,401,401,postindscorr(4),0.2,cmap,[],[],[]);
        delete(l3);
        for i=1:5
            l(i).LineWidth=1;
            ldash(i).LineWidth=1;
        end
        for i=1:size(ldash,1)
            ldash(i).LineStyle='--';
        end

        if m==2
            if plotind(j)==1
                ylabel({'Confidence axis (a.u.)'})
            else
                ylabel({'Outcome axis (a.u.)'})
            end
        end
        if m==4
            xlabel('Time from feedback onset (s)')
            if j==2
                leg1=legend(flipud(l(1:5,1)),'High','','','','Low');
                leg1.ItemTokenSize=[10,18];
                set(leg1,'ItemTokenSize',[10,18],'box','off');
                title(leg1,'Confidence');
            else
                lleg(1)=plot(1000*ones(2,1),1000*ones(2,1),'color','k','linewidth',1.5);
                lleg(2)=plot(1000*ones(2,1),1000*ones(2,1),'--','color','k','linewidth',1.5);
                leg2=legend(lleg,'Correct','Error');
                set(leg2,'ItemTokenSize',[25,18],'box','off');
                title(leg2,'Outcome');
            end
        else
            set(gca,'XTicklabel',[])
        end
        xaxis=get(gca,'xaxis');
        xaxis.FontSize=6;
        xaxis.Label.FontSize=7;
        yaxis=get(gca,'xaxis');
        yaxis.FontSize=6;
        yaxis.Label.FontSize=7;
        xlim([0,1]);
        set(gca,'XTick',0:0.25:1);
        if m<4
            set(gca,'XTickLabel',[]);
        else
            set(gca,'XTickLabel',[{'0'},{''},{'0.5'},{''},{'1'}]');
        end
        if m==1
            if j==1
                text(-0.6,0.99,'B','units','normalized','fontsize',10,'fontweight','bold')
            else
                text(-0.6,0.99,'E','units','normalized','fontsize',10,'fontweight','bold')
            end
        end
    end
end

ylims=[-1.25,2.25;-0.25,4.5;-0.5 1.6;0 5];
for m=1:4
    ax(m,3)=subplot(4,5,(m-1)*5+3);
        
    means=squeeze(scorebinscorr(:,:,1,117,2,m));
    err=NaN(5,2,2);
    err(:,:,1)=squeeze(scorebinscorr(:,:,1,117,2,m)-scorebinsstdcorr(:,:,1,117,2,m,1));
    err(:,:,2)=squeeze(scorebinsstdcorr(:,:,1,117,2,m,2)-scorebinscorr(:,:,1,117,2,m));
    
    l=[];
    l(1)=plot(bincent(m,:)-0.05,means(:,1),'o','markerfacecolor',colors(1,:),'markersize',3);
    hold on
    l(2)=plot(bincent(m,:)+0.05,means(:,2),'o','markerfacecolor',colors(2,:),'markersize',3);
    errorbar(bincent(m,:)-0.05,means(:,1),err(:,1,1),err(:,1,2),'.','marker','none','color','k','capsize',0);
    errorbar(bincent(m,:)+0.05,means(:,2),err(:,2,1),err(:,2,2),'.','marker','none','color','k','capsize',0);
    set(gca,'box','off','fontsize',7)
    
    if m==4
        xlabel('Confidence axis (a.u.)')
        leg=legend(l,'Correct','Error');
        set(leg,'ItemTokenSize',[10,18])
    elseif m==1
        text(-0.7,0.99,'C','units','normalized','fontsize',10,'fontweight','bold')
    elseif m==2
        ylabel('Outcome axis (a.u.)')
    end
    
    xaxis=get(gca,'xaxis');
    xaxis.FontSize=6;
    xaxis.Label.FontSize=7;
    yaxis=get(gca,'xaxis');
    yaxis.FontSize=6;
    yaxis.Label.FontSize=7;
    xlim([bincent(m,1)-diff(bincent(m,[1,5]))*0.1,bincent(m,5)+diff(bincent(m,[1,5]))*0.1])
    ylim(ylims(m,:));
    set(gca,'tickdir','out')
end
for m=1:4
        ax(m,4)=subplot(4,5,5*(m-1)+4);
        set(gca,'YLim',[-0.5 0.75],'fontsize',7)
        [l,~,l3]=plotFR2(squeeze(rconfoutcome(blockinds,:,m))',[],0.01,401,401,postindscorr(4:end),0.2,colors,[],[],[]);
        delete(l3);
        if m==4
            startfit=plot((round(startrpe(m))-57)*0.01,mean(rconfoutcome(round(startrpe(m)),:,m)),'d','color','k','markerfacecolor','k','markersize',5);
        elseif m==1
            text(-0.7,0.96,'D','units','normalized','fontsize',10,'fontweight','bold')
        end
        if m>1
            delete(l4);
        else
%             lab=title({'Confidence/Outcome';'Correlation'},'units','normalized','fontsize',8,'fontweight','bold');
%             lab.Position(2)=0.9;
        end
        if m<4
            set(gca,'XTicklabel',[]);
        end
        xaxis=get(gca,'xaxis');
        xaxis.FontSize=6;
        xaxis.Label.FontSize=7;
        yaxis=get(gca,'xaxis');
        yaxis.FontSize=6;
        yaxis.Label.FontSize=7;
        xlim([0,1]);
        set(gca,'XTick',0:0.25:1);
        if m<4
            set(gca,'XTickLabel',[]);
        else
            set(gca,'XTickLabel',[{'0'},{''},{'0.5'},{''},{'1'}]');
        end
        if m==2
            ylabel('Confidence/Outcome correlation')
        end
end
for m=1:4
    for i=1:5
        ax(m,i).Position=[0.09+0.2*(i-1),0.81-0.22*(m-1),0.11,0.17];
    end
end
%% Partial Least Squares
%%

m=4; %motor thalamus
subSamp=ismember(leadmappingAll.Area,cellgroups{m}) & ~any(trialnumcorr<2,2);

nUnits=nnz(subSamp);
trialnumSub=trialnumcorr(subSamp,:);
frsSubtrial=frscorrtrial(subSamp,:,(cumindscorr(4)-cumindscorr(2)+1):end,:);
frsSub=mean(frsSubtrial,4,'omitnan');
trialsideSub=trialside(subSamp,:,:);
[~,~,ic]=unique(leadmappingAll.PathAO(subSamp),'stable');

%create 50 pseudopopulations consisting of 100 trials each
ntrialsmax=100;
nreps=50;
frspseudopopall=splitTrials(frsSubtrial,trialinfocorr(subSamp,:,:,:),ntrialsmax*nreps,ic,trialnumSub);
frspseudopopall=reshape(frspseudopopall,[size(frspseudopopall,1:3),ntrialsmax,nreps]);
%%
%Assign values for low confidence (0.6) and high confidence (1). These
%correspond to a probability of being correct on these types of trials.
%Changes to these values do not change the results. 
%Assign values for correct (1) and error (0)
groups=[0.6,0.6,1,1;1,0,1,0]';
groups(:,3)=abs(groups(:,2)-groups(:,1)); %unsigned rewad prediction error)

Y=repmat(groups,ntrialsmax,1);
Y=zscore(Y);

t=17:20:157;
plotind=[6,6,6,6];
W=NaN(nnz(subSamp),2,157);
pctvar=NaN(2,2,157,nreps);

XLall=NaN(nnz(subSamp),2,157,nreps);
YLall=NaN(3,2,157,nreps);

tic
%For each pseudopopulation and each point in time perform PLS
for n=1:nreps
for i=1:size(frsSubtrial,3)
    X=reshape(frspseudopopall(:,:,i,:,n),nnz(subSamp),[])';
    
    nans=any(isnan(X),2);
    Ynonan=Y(~nans,:);
    X=X(~nans,:);
    
    X0all{i,n}=X-mean(X);
    Y0all{i,n}=Y-mean(Y);
    
    [XL,YL,~,~,betapls,pctvar(:,:,i,n),~,stats]=plsregress(X,Ynonan,2);
    W(:,:,i,n)=stats.W;
    XLall(:,:,i,n)=XL;
    YLall(:,:,i,n)=YL;
end
end

toc
%%

tic
expvar=NaN(2,157,nreps,2);
expvar0=NaN(2,157,nreps);
for n=1:nreps
    for i=1:size(frsSubtrial,3)
        totvar=var(X0all{i,n},[],'all'); %total variance at each point in time
        
        %Model firing rates at each point in time using  PLS weights for
        %the regressions before feedback (discind) and after feedback
        %(plotind). Calculate variance explained by these weights. 
        for j=1:2
            residvar=mean((X0all{i,n}-X0all{i,n}*W(:,j,t(discind(m)),n)*XLall(:,j,t(discind(m)),n)').^2,'all');
            expvar(j,i,n,1)=1-residvar./totvar;
            
            residvar=mean((X0all{i,n}-X0all{i,n}*W(:,j,t(plotind(m)),n)*XLall(:,j,t(plotind(m)),n)').^2,'all');
            expvar(j,i,n,2)=1-residvar./totvar;
        end
    end
end
toc
%%
%Average and normalize the loadings
YLmean(:,:,1)=mean(YLall(:,:,t(discind(m)),:)./vecnorm(YLall(:,:,t(discind(m)),:),2,1),4);
YLmean(:,:,2)=mean(YLall(:,:,t(plotind(m)),:)./vecnorm(YLall(:,:,t(plotind(m)),:),2,1),4);

YLmean=YLmean./vecnorm(YLmean,2,1);
%% Plot the PLS results, Fig S9
inds=[t(discind(m)),t(plotind(m))];
for j=1:2
    for i=1:2
        ax(j,i)=subplot(3,3,i+(j-1)*3);
        hold on
        for k=1:3
            bar(k,YLmean(k,i,j),'FaceColor',colors(j,:))
        end
        set(gca,'tickdir','out','box','off','YLim',[-1 1],'XLim',[0.5 3.5],'fontsize',8)
        if i==1
            ylabel('Loading (a.u.)')
            if j==1
                text(-0.25,1.12,'Pre-feedback','units','normalized','fontsize',10,'fontweight','bold')
                text(-0.39,1.15,'A','units','normalized','fontsize',10,'fontweight','bold')
            else
                text(-0.25,1.12,'Post-feedback','units','normalized','fontsize',10,'fontweight','bold')
                text(-0.39,1.15,'C','units','normalized','fontsize',10,'fontweight','bold','fontweight','bold')
            end
        else
            set(gca,'YTickLabel',[])
        end
        if j==2
            set(gca,'XTick',1:3,'XTickLabel',{'Confidence','Outcome','|Confidence-Outcome|'},'XTickLabelRotation',30);
        else
            titl=title(['Component ',num2str(i)]);
            set(titl,'Units','normalized','Position',[0.5,0.95]);
            set(gca,'XTickLabel',[])
        end
    end
    ax(j,3)=subplot(3,3,3*j);
    bar(mean(expvar(:,inds(j),:,j),3),'k')
    set(gca,'tickdir','out','box','off','YLim',[0 0.2],'fontsize',8)
    ylabel('Fraction variance explained')
    if j==1
        text(-0.35,1.15,'B','units','normalized','fontsize',10,'fontweight','bold')
    else
        text(-0.35,1.15,'D','units','normalized','fontsize',10,'fontweight','bold')
        xlabel('Component')
    end
end

ax(3,1)=subplot(3,3,7:9);
set(gca,'tickdir','out','box','off','YLim',[0 0.2],'fontsize',8)
[l,~,l3,l4]=plotFR2(squeeze(mean(expvar(1,:,:,:),3))',[],0.01,401,preindscorr(4:end),postindscorr(4:end),0.2,colors(1:2,:),eventnames(4),[],[]);
l4.Rotation=0;
l4.Position(2)=0.17;
l3.YData(2)=0.15;
xlabel('Time (s)')
ylabel('Fraction variance explained')
leg2=legend('Pre-feedback','Post-feedback');
set(leg2,'ItemTokenSize',[10,18]);
title(leg2,'PLS Component 1')
text(-0.1096,1.13,'E','units','normalized','fontsize',10,'fontweight','bold')

for j=1:2
    for i=1:2
        ax(j,i).Position=[0.1+0.3*(i-1),0.72-0.29*(j-1),0.25,0.23];
    end
    ax(j,3).Position=[0.74,0.72-0.29*(j-1),0.25,0.23];
end
ax(3,1).Position=[0.1,0.08,0.89,0.23];
