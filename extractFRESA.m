function [frsAll,frsAlltrial,trialnumAll,leadmappingAll,preinds,postinds,pretimes,posttimes,cuminds,typeOut,muOut,stdevOut,trialinfoAll,infoCols] = extractFRESA(neurons,blocks,typesIn,typeComps,pathalign,leadmapping,pretimes,posttimes,eventOrd,muIn,stdevIn,trialinfoIn)
        
    type=makeType(typeComps{1},typesIn{1});
    typeOut{1}=type;
    
    allTypes=cell(1,2);
    allTypes{1}=cell(length(typeComps{1}{1}),1);
    for i=1:length(typeComps{1})
        for j=1:length(typeComps{1}{1})
            allTypes{1}{j}=[allTypes{1}{j},typeComps{1}{i}{j}];
        end
    end
    allTypes{2}=cell(length(typeComps{2}{1}),1);
    for i=1:length(typeComps{2})
        for j=1:length(typeComps{2}{1})
            allTypes{2}{j}=[allTypes{2}{j},typeComps{2}{i}{j}];
        end
    end
    
    if nargin<9 || isempty(eventOrd)
        eventOrd=[2,4,10,9];
    end
    if nargin<7 || isempty(pretimes)
        [frtrial,trialnum,types,preinds,postinds,pretimes,posttimes,cuminds,leads,quality,trialinfo,infoCols]=neurons.extractFRs(eventOrd,type',1:size(typesIn{1},1),[],[],allTypes{1}');
    else
        [frtrial,trialnum,types,preinds,postinds,pretimes,posttimes,cuminds,leads,quality,trialinfo,infoCols]=neurons.extractFRs(eventOrd,type',1:size(typesIn{1},1),pretimes,posttimes,allTypes{1}');
    end
    
    if nargin<10
        frmerged=reshape(permute(frtrial,[1,3,4,2]),size(frtrial,1),size(frtrial,3),[],1);
        mu=mean(reshape(frmerged(:,:,:),size(frtrial,1),[]),2,'omitnan');
        stdev=std(reshape(frmerged(:,:,:),size(frtrial,1),[]),[],2,'omitnan');
    else
        mu=muIn(1:size(frtrial,1));
        stdev=stdevIn(1:size(frtrial,1));
        
        muIn(1:size(frtrial,1))=[];
        stdevIn(1:size(frtrial,1))=[];
    end
    frtrial=bsxfun(@times,bsxfun(@minus,frtrial,mu),1./stdev);
    frs=squeeze(mean(frtrial,4,'omitnan'));
    
    muOut=mu;
    stdevOut=stdev;
    
    type=makeType(typeComps{2},typesIn{2});
       
    trialnumesa=cell(length(blocks),1);
    esatrialcell=trialnumesa;
    infoesa=trialnumesa;
    for i=1:length(blocks)
        [esatemp,trialnumtemp,leadstemp,trialinfotemp]=blocks(i).extractEsa(pathalign,pretimes,posttimes,type{i},1:size(typesIn{2},1),allTypes{2}{i});
        esatrialcell{i}=esatemp;
        trialnumesa{i}=trialnumtemp;
        leadsesa{i}=leadstemp;
        infoesa{i}=trialinfotemp;
    end

    typeOut{2}=type;
    
    maxTrialsPerBlock=cellfun(@(x) size(x,4),esatrialcell);
    leadsPerBlock=[0,cumsum(cellfun(@(x) size(x,1),esatrialcell))'];
    esatrial=NaN(leadsPerBlock(end),length(types),size(esatrialcell{1},3),max(maxTrialsPerBlock));
    trialinfoesa=NaN(leadsPerBlock(end),length(types),max(maxTrialsPerBlock),2+size(allTypes{2}{1},2));
    for i=1:length(esatrialcell)
        esatrial(leadsPerBlock(i)+1:leadsPerBlock(i+1),:,:,1:maxTrialsPerBlock(i))=esatrialcell{i};
        trialinfoesa(leadsPerBlock(i)+1:leadsPerBlock(i+1),:,1:maxTrialsPerBlock(i),:)=infoesa{i};
    end
    
    leadsesa=vertcat(leadsesa{:});
    blockid=repelem((1:length(blocks))',cellfun(@(x) size(x,1),esatrialcell));
    
    muainds=ismember(leadsesa,leads);
    leadsesa=leadsesa(~muainds);
    esatrial=esatrial(~muainds,:,:,:);
    trialinfoesa=trialinfoesa(~muainds,:,:,:);
    blockid=blockid(~muainds);
    
    trialnumesa=repelem(vertcat(trialnumesa{:}),cellfun(@(x) size(x,1),esatrialcell),1);
    trialnumesa=trialnumesa(~muainds,:);    
    
    [~,matchingLeads]=ismember(leadsesa,leadmapping.leadID);
    leadmappingesa=leadmapping(matchingLeads,:);
    
    [~,matchingLeads]=ismember(leads,leadmapping.leadID);
    leadmappingmua=leadmapping(matchingLeads,:);
    
    leadmappingAll=vertcat(leadmappingmua,leadmappingesa);
    leadmappingAll.neuron=[true(size(frtrial,1),1);false(size(esatrial,1),1)];
    leadmappingAll.id=[(1:size(frtrial,1))';blockid];
    leadmappingAll.quality(1:length(leads))=quality;
    leadmappingAll.quality(length(leads)+1:end)=NaN;
    
    if nargin<10
        esamerged=reshape(permute(esatrial,[1,3,4,2]),size(esatrial,1),size(esatrial,3),[],1);
        mu=mean(reshape(esamerged(:,:,:),size(esatrial,1),[]),2,'omitnan');
        stdev=std(reshape(esamerged(:,:,:),size(esatrial,1),[]),[],2,'omitnan');
    else
        mu=muIn;
        stdev=stdevIn;
    end
    esatrial=bsxfun(@times,bsxfun(@minus,esatrial,mu),1./stdev);
    
    muOut=[muOut;mu];
    stdevOut=[stdevOut;stdev];
    
    preindsesa=3001+round(pretimes*1000);
    postindsesa=3001+round(posttimes*1000);
    cumindsesa=[0,cumsum(postindsesa-preindsesa+1)];
    esas=squeeze(mean(esatrial,4,'omitnan'));
    
    
    frsAll=vertcat(frs,esas);
    frsAlltrial=vertcat(frtrial,esatrial);
    
    trialnumAll=sum(any(~isnan(frsAlltrial),3),4);
    
    trialinfoAll=vertcat(trialinfo,trialinfoesa);
    
end

function type = makeType(typeComps,types)
    
    typeCat=[typeComps{:}];
    N=size(typeCat,1);
    type=cell(N,1);
    for i=1:N
        type{i}=zeros(size(typeCat{i},2),1);
        for j=1:size(types,1)
            subType=types(j,:);
            ignoreCat=isnan(subType);
            subType=subType(~ignoreCat);
            type{i}=type{i}+j*ismember([typeCat{i,~ignoreCat}],subType,'rows');
        end
    end
end