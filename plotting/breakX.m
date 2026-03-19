function an = breakX(ax,time,cuminds,winSpace,boxHeight)
    
    nEvents=length(cuminds)-1;
    
    ylims=ax.YLim;
    h=diff(ylims);
    
    for j=1:(nEvents-1)
        blockpos=[time(cuminds(j+1))+winSpace*(j-1),ylims(1)-boxHeight(1)*h,winSpace,boxHeight(2)*h];
        blockpos(1)=((blockpos(1)-ax.XLim(1))/range(ax.XLim))*ax.Position(3)+ax.Position(1);
        blockpos(2)=((blockpos(2)-ax.YLim(1))/range(ax.YLim))*ax.Position(4)+ax.Position(2);
        blockpos(3)=blockpos(3)/range(ax.XLim)*ax.Position(3);
        blockpos(4)=blockpos(4)/range(ax.YLim)*ax.Position(4);
        an(j)=annotation('rectangle',blockpos,'FaceColor','w','FaceAlpha',1,'EdgeColor','none');
    end
    
end