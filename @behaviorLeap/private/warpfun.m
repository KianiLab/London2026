function omega=warpfun(tnorm,alpha,beta)

N=size(alpha,2);
% nknots=size(alpha,1);
% slope=diff(beta)./diff(alpha);
% tnorm=(t-1)./(T-1);
% tbins=arrayfun(@(x) discretize(tnorm,alpha(:,x)),1:N,'uniformoutput',false);
% tbins=horzcat(tbins{:});
% omega=arrayfun(@(y) arrayfun(@(x) beta(x,y) + slope(x,y)*(tnorm(tbins(:,y)==x)-alpha(x,y)),1:(nknots-1),'uniformoutput',false),1:N,'uniformoutput',false);
% omega=cellfun(@(x) vertcat(x{:}),omega,'UniformOutput',false);
% omega=horzcat(omega{:});

% omega=zeros(size(tnorm,1),N);
% tnorm=(t-1)./(T-1);
% omega=arrayfun(@(x) interp1(alpha(:,x),beta(:,x),tnorm),1:N,'uniformoutput',false);
% omega=horzcat(omega{:});
% F=griddedInterpolant(alpha(:,1),beta(:,1),'linear','linear');
% for i=1:N
%     F.GridVectors{1}=alpha(:,i);
%     F.Values=beta(:,i);
%     omega(:,i)=F(tnorm);
% end

% nknots=size(alpha,1);
% omega=zeros(length(tnorm),N);
% slope=diff(beta,1,1)./diff(alpha);
% talphadiff=tnorm-permute(alpha,[3,1,2]);
% binlog=talphadiff(:,1:(nknots-1),:)>=0 & talphadiff(:,2:nknots,:)<=0;
% for j=1:N
%     for i=1:(nknots-1)
%         omega(binlog(:,i,j),j)=beta(i,j)+talphadiff(binlog(:,i,j),i,j).*slope(i,j);
%     end
% end
% omega(omega<0)=0;
% omega(omega>1)=1;

omega=zeros(length(tnorm),N);
for j=1:N
    omega(:,j)=matlab.internal.math.interp1(alpha(:,j),beta(:,j),'linear','linear',tnorm);
end

end