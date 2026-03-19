function [l,l2,l3,l4] = plotFR(frs,binwidth,winCent,preinds,postinds,spacing,colors,eventnames,sig,sigColors,ax)
    
    cuminds=[0,cumsum(postinds-preinds+1)];
    nEvents=length(preinds);
    if length(spacing)==1
        winSpace=spacing;
        tickSpace=spacing;
    elseif length(spacing)==2
        winSpace=spacing(1);
        tickSpace=spacing(2);
    end
    
    time=0:binwidth:binwidth*(size(frs,3)-1);
    timeEvents=time(winCent-preinds+cuminds(1:end-1)+1)+winSpace*(0:(nEvents-1)); %FIXED OFF BY ONE ERROR
        
    nTicksPre=floor(((400-preinds)*binwidth)/(tickSpace*1.1));
    nTicksPost=floor(((postinds-400)*binwidth)/(tickSpace*1.1));
    
    ticksPre=arrayfun(@(x,y) y + (-(x*tickSpace):tickSpace:0),nTicksPre,timeEvents,'UniformOutput',false);
    ticksPost=arrayfun(@(x,y) y + (tickSpace:tickSpace:(tickSpace*x)),nTicksPost,timeEvents,'UniformOutput',false);
    
    tickLabsPre=arrayfun(@(x) -(x*tickSpace):tickSpace:0,nTicksPre,'UniformOutput',false);
    tickLabsPost=arrayfun(@(x) tickSpace:tickSpace:(tickSpace*x),nTicksPost,'UniformOutput',false);
    
    ticks=[ticksPre{:},ticksPost{:}];
    [ticks,tickinds]=sort(ticks);
    
    tickLabs=[tickLabsPre{:},tickLabsPost{:}];
%     noLab=mod(tickLabs,tickSpace*2)~=0;
    noLab=min(abs(abs(tickLabs)-(0:(tickSpace*2):max(tickLabs))'))>1e-10;
    tickLabs=string(tickLabs);
    tickLabs(noLab)="";
    
    tickLabs=tickLabs(tickinds);
    
    if nargin<11
        ax=gca;
    end
    
    if isempty(sigColors)
        sigColors=zeros(size(sig,2),3);
    end
    
    hold on
    
    if size(frs,2)==1
        frsmean=mean(frs,'omitnan');
        frse=std(frs,'omitnan')./sqrt(sum(~isnan(frs)));
    else
        frsmean=squeeze(mean(frs,'omitnan'));
        frse=squeeze(std(frs,'omitnan')./sqrt(sum(~isnan(frs))));
    end
    
    for k=1:size(frs,2)
        for j=1:length(preinds)
            blockinds=(cuminds(j)+1):(cuminds(j+1));
%             blockinds(any(isnan(frsmean(:,blockinds))))=[];
            blockinds(isnan(frsmean(k,blockinds)))=[];
            if ~isempty(blockinds)
                patch(ax,[time(blockinds),fliplr(time(blockinds))]+(j-1)*0.2,[squeeze(frsmean(k,blockinds)-frse(k,blockinds)),...
                    fliplr(squeeze(frsmean(k,blockinds)+frse(k,blockinds)))],colors(k,:),'FaceAlpha',0.5,'EdgeColor','none')
            end
        end
    end
    
    xlim([-winSpace,time(end)+winSpace*nEvents]);
%     ylim([-0.5 1.25]);
    ylims=ax.YLim;
    
    for k=1:size(frs,2)
        for j=1:length(preinds)
            blockinds=(cuminds(j)+1):(cuminds(j+1));
%             blockinds(any(isnan(frsmean(:,blockinds))))=[];
            blockinds(isnan(frsmean(k,blockinds)))=[];
            if ~isempty(blockinds)
                l(k)=plot(ax,time(blockinds)+(j-1)*winSpace,squeeze(frsmean(k,blockinds))','color',colors(k,:),'linewidth',1.5);
            end
        end
    end
   
    
    l3=line(repmat(timeEvents,2,1),repmat([1 0.6]'.*ylims',1,nEvents),'color',[0.5,0.5,0.5],'linewidth',1);
    if ~isempty(eventnames)
        l4=text(timeEvents-0.2,sum([0.2,1].*ylims)*ones(1,nEvents),eventnames,'horizontalAlignment','left','rotation',85,'Color',[0,0,0],'FontSize',round(ax.FontSize*1));
    end
    
    if ~isempty(sig)
        for j=1:length(preinds)
            blockinds=(cuminds(j)+1):(cuminds(j+1));
            blockinds(any(isnan(frsmean(:,blockinds))))=[];
            if ~isempty(blockinds)
                for i=1:size(sig,1)
                    l2(i)=plot(time(blockinds)+(j-1)*winSpace,sig(i,blockinds)*ylims(1)+0.04*diff(ylims)*i,...
                        'color',sigColors(i,:),'LineWidth',2,'linestyle','none','marker','o','markersize',5,...
                        'markerindices',1:20:length(blockinds),'markerFaceColor',sigColors(i,:),'MarkerEdgeColor','none');
                end
            end
        end
    else
        l2=[];
    end
    
    set(gca,'box','off','TickDir','out','XTick',ticks,'XTickLabels',tickLabs,'XTickLabelRotation',70);
        
end