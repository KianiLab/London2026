function [alphaFinal,betaFinal,omegaFinal,Ffinal,Fupdated,Fhistory]=warpSolver(X,Xtilda,alpha,beta,alpha1,beta1,nrestarts,Niter,Q)

T=size(X,2);
N=size(X,1);
tnorm=((1:T)'-1)./(T-1);

Xperm=permute(X,[2,1,3]);
omega=warpfun(tnorm,alpha,beta);
rho2=sum(abs(omega-tnorm));
omega(omega<0)=0;
omega(omega>1)=1;

W=arrayfun(@(x) piecewiseWarp((1:T)',T,omega(:,x)),1:N,'uniformoutput',false);

%Q=1;
Qinit=Q;
interpolant=arrayfun(@(x) griddedInterpolant(((1:T)-1)./(T-1),Xtilda(:,x),'linear','none'),1,'uniformoutput',false);
% WX=arrayfun(@(x) interpolant{x}(omega),1:4,'uniformoutput',false);
% WX=cat(3,WX{:});
% F=sum(sum((WX-Xperm).^2,1),3)+3*rho2;

% templatenonan=~isnan(Xtilda);
% templatenonan=interp1(tnorm,double(templatenonan),omega);
WX=interpolant{1}(omega);
templatenonan=~isnan(WX);
sqdiff=(WX-Xperm).^2;
sqdiff(isnan(sqdiff) & templatenonan)=10;
% sqdiffnans=isnan(sqdiff);
% sqdiff(sqdiffnans & templatenonan)=10;

templatenonanorig=find(~isnan(Xtilda));
Ntemplate=nnz(templatenonanorig);
outofrange=(Ntemplate-arrayfun(@(x) nnz(ismember(templatenonanorig,1+round(omega(:,x)*T))),1:N))*10;
F=mean(sqdiff,1,'omitnan')+0.001*rho2 + outofrange;

% WX=arrayfun(@(x) sum(sum((interpolant{x}(omega)-Xperm(:,:,x)).^2,1,'omitnan'),3),1,'uniformoutput',false);
% F=sum(vertcat(WX{:}),1)+0.2*rho2;

cellinds=1:N;

alphaFinal=alpha;
betaFinal=beta;
omegaFinal=omega;

Ffinal=F;
Fhistory=zeros(Niter+1,N);
Fhistory(1,:)=F;
Fupdated=false(1,N);
for i=1:nrestarts
    iter=1;
    Fnewindtot=false(1,N);
    if i>1
        alpha=alpha1;
        beta=beta1;
    end
    while iter<=Niter
        
        %alphaPrime=alpha+Q*randn(2,N);
        %alphaPrime=sort(alphaPrime,1);
        %alphaPrime=(alphaPrime-alphaPrime(1,:))./diff(alphaPrime([1,end],:));
        alphaPrime=alpha;
        betaPrime([1,3],:)=beta([1,3],:)+Q*randn(2,N);
        betaPrime=sort(betaPrime,1);
        betaPrime(3,:)=max(betaPrime(3,:),betaPrime(1,:)+0.4526);
        betaPrime(2,:)=betaPrime(1,:)+0.4525;
%         betaPrime(2,:)=max(betaPrime(2,:),betaPrime(1,:)+0.2);
        
        %     omegaprime=warpfun((1:T)',T,alphaPrime,betaPrime);
        %     Wprime=piecewiseWarp((1:T)',T,omegaprime);
        %     WX=Wprime*Xtilda;
        %     omeganorm=(omegaprime-1)./(T-1);
        %     rho2=sum(abs(omegaprime-tnorm'));
        %     Fnew=arrayfun(@(x) sum((WX(inds(:,x),:)-squeeze(X(x,:,:))).^2,'all')+3*rho2(x),1:33);
        
        omegaprime=warpfun(tnorm,alphaPrime,betaPrime);
        rho2=sum(abs(omegaprime-tnorm));
        omegaprime(omegaprime<0)=0;
        omegaprime(omegaprime>1)=1;
        
        
%         WX=arrayfun(@(x) interpolant{x}(omegaprime),1:4,'uniformoutput',false);
%         WX=cat(3,WX{:});
%         Fnew=sum(sum((WX-Xperm).^2,1),3)+3*rho2;
        WX=interpolant{1}(omegaprime);
        templatenonan=~isnan(WX);
        sqdiff=(WX-Xperm).^2;
        sqdiff(isnan(sqdiff) & templatenonan)=10;
%         sqdiffnans=isnan(sqdiff);
%         sqdiff(sqdiffnans & templatenonan)=10;
        outofrange=(Ntemplate-arrayfun(@(x) nnz(ismember(templatenonanorig,1+round(omegaprime(:,x)*T))),1:N))*10;
        Fnew=mean(sqdiff,1,'omitnan')+0.001*rho2 + outofrange;
%         WX=arrayfun(@(x) sum(sum((interpolant{x}(omegaprime)-Xperm(:,:,x)).^2,1,'omitnan'),3),1,'uniformoutput',false);
%         Fnew=sum(vertcat(WX{:}),1)+0.2*rho2;
        
        Fnewind=Fnew<F;
        Fnewindtot=Fnewindtot|Fnewind;
        
        if any(Fnewind)
            %         disp('update')
            
            %         break
            
            F(Fnewind)=Fnew(Fnewind);
            Fhistory(iter+1,:)=F;
            %         Ftot(iter+1)=sum(F);
            beta(:,Fnewind)=betaPrime(:,Fnewind);
            alpha(:,Fnewind)=alphaPrime(:,Fnewind);
            omega(:,Fnewind)=omegaprime(:,Fnewind);
%             iter
%             break
            
            %         omegaprime=warpfun(tnorm,alphaPrime(:,Fnewind),betaPrime(:,Fnewind));
            %         Wprime=piecewiseWarp((1:T)',T,omegaprime);
            %         W(Fnewind)=mat2cell(Wprime,repmat(T,nnz(Fnewind),1),T);
            % %         W(Fnewind)=mat2cell(Wprime(inds(:,Fnewind),:),repmat(T,nnz(Fnewind),1),T);
            %         WtWnew=cellfun(@(x) x'*x,W(Fnewind),'uniformoutput',false);
            %         WtWold=WtW(Fnewind);
            %         for i=1:nnz(Fnewind)
            %             WtWsum=WtWsum+WtWnew{i}-WtWold{i};
            %         end
            %         WtW(Fnewind)=WtWnew;
            %         WtXnew=arrayfun(@(x,y) x{:}'*squeeze(X(y,:,:)),W(Fnewind),cellinds(Fnewind),'UniformOutput',false);
            %         WtXsum=WtXsum-sum(cat(3,WtX{Fnewind}),3)+sum(cat(3,WtXnew{:}),3);
            %         WtX(Fnewind)=WtXnew;
            %
            %         dWtWsum=decomposition(WtWsum,'banded');
            %         Xtilda=dWtWsum\WtXsum;
            %
            %         for i=1:4
            %             interpolant{i}.Values=Xtilda(:,i);
            %         end
        else
            %         Ftot(iter+1)=Ftot(iter);
            Fhistory(iter+1,:)=F;
        end
        
        Q=Q*(10^(-0.01));
        Q=max(Q,0.01);
        
        iter=iter+1;
%         if mod(iter,1000)==0
%             iter
%             toc
%         end
        
        
    end
    if i>1
        Findtot=false(1,N);
        Findtot(Fnewindtot)=F(Fnewindtot)<Ffinal(Fnewindtot);
    else
        Findtot=Fnewindtot;
    end
    Q=Qinit;
    alphaFinal(:,Findtot)=alpha(:,Findtot);
    betaFinal(:,Findtot)=beta(:,Findtot);
    omegaFinal(:,Findtot)=omega(:,Findtot);
    Ffinal(Findtot)=F(Findtot);
    Fupdated=Fupdated|Findtot;
%     if any(Fupdated)
%         break
%     end
end