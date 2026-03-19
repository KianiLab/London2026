function [l1,l3,l4] = plotFR2d(frsmean,binwidth,winCent,preinds,postinds,spacing,cmap,eventnames,sig,dynamicclusts,stableclusts)


    frsmean2=frsmean;
    plotbounds=[min(frsmean,[],'all'),max(frsmean,[],'all')];
    frsmean3=frsmean;
    if nargin<9
        sigplot=false;
        sig=true(size(frsmean));
    else
        sigplot=true;
        frsmean2(~sig)=0;
        frsmean(sig)=0;
    end
    
    if nargin<10
        sigplot2=false;
    else
        sigplot2=true;
%         frsmean3(~sig2)=NaN;
%         frsmean3(sig2)=10;
    end
    
    if ~isempty(eventnames)
        [~,~,l3,l4]=plotFR2(zeros(1,size(frsmean,1)),[],binwidth,winCent,preinds,postinds,spacing,cmap(1,:),eventnames,[],[]);
    else
        [~,~,l3]=plotFR2(zeros(1,size(frsmean,1)),[],binwidth,winCent,preinds,postinds,spacing,cmap(1,:),eventnames,[],[]);
    end
    xticks=get(gca,'XTick');
    xticklabs=get(gca,'XTickLabel');
    xlims=get(gca,'XLim');
    
    for i=1:length(preinds)
        linedata{i}=l3(i).XData;
        if ~isempty(eventnames)
            textdata{i}=l4(i).Position;
        end
    end

    time=0:binwidth:binwidth*(size(frsmean,2)-1);
    cuminds=[0,cumsum(postinds-preinds+1)];
    cla
    hold on
    l1=[];
    for i=1:length(preinds)
        for j=1:length(preinds)
            blockindsx=(cuminds(i)+1):(cuminds(i+1));
            blockindsy=(cuminds(j)+1):(cuminds(j+1));
            if sigplot
%                 l1(i,j)=surf(time(blockindsy)+(j-1)*spacing,time(blockindsx)+(i-1)*spacing,frsmean(blockindsx,blockindsy),'EdgeColor','none','FaceAlpha',0.5,'FaceColor',[0.5 0.25 0.5]);
%                 l1(i,j)=surf(time(blockindsy)+(j-1)*spacing,time(blockindsx)+(i-1)*spacing,frsmean(blockindsx,blockindsy),'EdgeColor','none','FaceAlpha',0.5);                
%                 l1(i,j)=surf(time(blockindsy)+(j-1)*spacing,time(blockindsx)+(i-1)*spacing,frsmean2(blockindsx,blockindsy),'EdgeColor','none','FaceAlpha',0.05,'FaceColor',[0.75 0.75 0.25]);
                l1(i,j)=surf(time(blockindsy)+(j-1)*spacing,time(blockindsx)+(i-1)*spacing,frsmean2(blockindsx,blockindsy),'EdgeColor','none','FaceAlpha',1);
            else
                l1(i,j)=surf(time(blockindsy)+(j-1)*spacing,time(blockindsx)+(i-1)*spacing,frsmean(blockindsx,blockindsy),'EdgeColor','none');
            end
%             if sigplot2
%                 surf(time(blockindsy)+(j-1)*spacing,time(blockindsx)+(i-1)*spacing,frsmean3(blockindsx,blockindsy),'EdgeColor','none','FaceColor',[0.92 0.7 0.92],'FaceAlpha',0.35);
%             end
            
        end
    end
    
    if sigplot2
        if ~isempty(dynamicclusts)     
            for k=1:length(dynamicclusts)
                if dynamicclusts(k).p<0.05
                    boundind=boundary(dynamicclusts(k).PixelList(:,1),dynamicclusts(k).PixelList(:,2),1);
                    boundpts=dynamicclusts(k).PixelList(boundind,:);
                    boundpts=time(boundpts)+(discretize(boundpts,cuminds,'IncludedEdge','right')-1)*spacing;
                    plot3(boundpts(:,1),boundpts(:,2),2*ones(length(boundind),1),'-','color',[1 1 1],'linewidth',0.75)
                end
            end
        end
        if nargin>10 && ~isempty(stableclusts)
            boundpts=time(stableclusts)+(discretize(stableclusts,cuminds,'IncludedEdge','right')-1)*spacing;
            for k=1:size(boundpts,1)
                line(boundpts(k,[1,2,2,1,1]),boundpts(k,[1,1,2,2,1]),10*ones(1,5),'color','k','linewidth',0.75)
            end
        end
    end
    
    maxfr=max(frsmean,[],'all');
    linez=maxfr*2;
    
    for i=1:length(preinds)
        line(linedata{i},[xlims(1)+range(xlims)*0.05 xlims(2)],[linez,linez],'color','k')
        line([xlims(1) xlims(1)+range(xlims)*0.95],linedata{i},[linez,linez],'color','k')
        if ~isempty(eventnames)
            l4(i,1)=text(xlims(2),textdata{i}(1),eventnames(i),'FontSize',7,'rotation',270,'horizontalalignment','center');
            l4(i,2)=text(textdata{i}(1),xlims(1),eventnames(i),'FontSize',7,'horizontalalignment','center');
        end
    end
    
    
    set(gca,'tickdir','out','box','off','XTick',xticks,'XTickLabel',xticklabs,...
        'YTick',xticks,'YTickLabel',xticklabs,'XLim',xlims,'YLim',xlims,'FontSize',7,...
        'YDir','reverse','XAxisLocation','bottom');
    
    colormap(gca,cmap);