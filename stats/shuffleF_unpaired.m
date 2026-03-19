function [sse,beta,predOut,subsetiter] = shuffleF_unpaired(X,Y,ind,leastNansCol)

% Find the F-statistic of many linear systems of the form X*beta=Y
% including with shuffled data. Y can have many columns corresponding to
% solving for coefficients with the same design matrix. For example, Y may
% have one column for each timepoint if we are fitting the same linear
% model at each point in time. Missing data for Y is allowed. We use the
% Cholesky method that is used in the mixed effects solution.
%
% Inputs
%
%   X: Fixed effects design matrix: Ntrials x p(number of terms). Note that
%   categorical effects with r categories are represented by p=r-1 columns. X
%   should not have NaNs. The missing data structure is defined by NaNs in
%   Y. If a row of X is NaN, that row should just be deleted in X and Y. We
%   do not support missing entries of X. These would need to be
%   extrapolated in some fashion.
%
%   Y: Data to fit: Ntrials x Ntimes. Each column is represents data to
%   which the linear model specified by X should be fit. For exampe, this
%   could be firing rates at each point in time.
%
%   ind: Shuffling order of Y: Ntrials x niter (the number of shuffles).
%   Each column is shuffled order of ROWS in Y. We shuffle Y as entire
%   rows. If each row is Y is the firing rate of a neuron on a trial, the
%   entire trial (all timepoints) are moved together.
%   This input allows an shuffling order to be calculated in any fashion.
%   This function will then calculate the resulting F-statistics at each
%   point in time for each shuffle.
%
%   leastNansCol: Which column in Y to check for NaNs upfront. This should
%   be the most complete column of Y. This is used to reduce computation
%   time.
%   If all columns of Y have NaNs in certain rows, we should remove these
%   rows from X and Y before solving. leastNansCol tells us in which column
%   to search for these rows. We could alternatively calculate this within
%   this function but this is a slow calculation that the user may know
%   ahead of time given the structure of the data.
%
%   F: The F-statistics of the linear fit for each column of Y and each
%   shuffle: niter x Ntimes. These are F-statistics for the null hypothesis
%   that all coefficents (beta) are equal to 0. For this to be meaningful,
%   beta and X should probably represent a single effect.
%   The motivation for this restriction is that testing different effects
%   often requires different shuffling strategies, so the input
%   shuffling indices for testing an effect A should probably be different
%   than those for testing an effect B. If this is not a concern, and beta
%   represents coefficients of multiple effects, then we may wish to
%   calculate multiple F-statistics for each time point and shuffle. Each
%   F-statistic would be for the equality of subgroups of beta.
%   Doing this requires changing the code for F-statistic calculation.

p=size(X,2); %number of beta terms
nTimes=size(Y,2); %number of time points
niter=size(ind,2); %number of shuffles

% y=y(ind,:);

%It is faster to sort rows of Y by selecting rows of Y in order and placing
%them into the shuffled locations of shuffled Y.
[~,I]=sort(ind);

sse=NaN(niter,nTimes); %pre-allocate
y=zeros(size(Y));
for j=1:niter
    y(I(:,j),:)=Y;
    
    %Find which rows to use. leastNansCol does not change between
    %iterations so specifying this an input reduces computation time.
    subsetiter=~isnan(y(:,leastNansCol));
    Xiter=X(subsetiter,:);
    yiter=y(subsetiter,:);
    nsubset=nnz(subsetiter);
    
    yNan=isnan(yiter);
    timeswNan=sum(yNan)~=0;
    nantimes=nnz(timeswNan);
    
    %Calculate XtX. If there are timepoints with NaNs, these will have different XtX.
    Xrep=bsxfun(@times,Xiter,permute(~yNan(:,timeswNan),[1,3,2]));
    blkdiagInds=bsxfun(@plus,reshape(bsxfun(@plus,(1:p)',(0:(p-1)).*p.*nantimes),[],1),[0,((p*nantimes+1)*p)*(1:(nantimes-1))]);
    [blkdiagIndsX,blkdiagIndsY]=ind2sub([p*nantimes,p*nantimes],blkdiagInds);
    Rvals=zeros(p^2*nantimes,1);
    failed=false;
    for i=1:nnz(timeswNan)
        Xnonan=Xrep(:,:,i);
        [Riter,failed]=cholWrap(Xnonan'*Xnonan,10);
        if failed
            break;
        end
        Rvals((p^2*(i-1)+1):(p^2*i))=Riter;
    end
    if failed
        sse(j,:)=NaN;
        continue;
    end
    if nantimes
        R=sparse(blkdiagIndsX,blkdiagIndsY,Rvals,p*nantimes,p*nantimes);
    end
    [Rnonan,failed]=cholWrap(Xiter'*Xiter,10);
    if failed
        sse(j,:)=NaN;
        continue;
    end
    
    %Form Xty. If there are timepoints with NaNs, these will have different XtX.
    if nantimes
        Xty=zeros(p,nTimes);
        Xty(:,timeswNan)=squeeze(sum(bsxfun(@times,permute(Xiter,[1,3,2]),yiter(:,timeswNan)),'omitnan'))';
        Xty(:,~timeswNan)=Xiter'*yiter(:,~timeswNan);
    else
        Xty=Xiter'*yiter;
    end
    
    % Solve the normal equations:
    % Rt*cbeta=Xty
    % R*beta=cbeta;
    %
    % Then calculate F: (beta'*RtR*beta)/(dF*mse)
    %
    % Important: a more general expression for F is
    % (beta'*inv(cov)*beta)/(dF), where cov is the covariance matrix
    % corresponding only to the effects whos equality we are testing for. 
    % Cov = mse*inv(X'X)=mse*inv(R'R).
    % If we are calculating the F-statistic for beta=0, then we use the
    % full covariance matrix and inv(cov) is just R'R/mse.
    % If we want to implement calculation of the F-statistic for only
    % certain factors in beta, this simplification does not hold. Instead
    % we need to calculate Cov or inv(R'R) and then use the appropriate
    % submatrix of this. 
    % If the submatrix of Cov is Cov_i, then
    % F=(beta'*inv(Cov_i)*beta)/(dF*mse) = (beta'*(Cov_i\beta))/(dF*mse).
    % An implementation of this is ued in LinearMixedModelFit.
    %
    % Implemented separately in the cases of NaN timepoints and no-NaN
    % timepoints
    
    beta=Rnonan\(Rnonan'\Xty(:,~timeswNan));
    if nantimes
        
        betaAll=zeros(p,nTimes);
        betaAll(:,~timeswNan)=beta;
        Xty=reshape(Xty(:,timeswNan),[],1);

        beta=R\(R'\Xty);
        
        betaReshape=reshape(beta,p,nantimes);
        
        betaAll(:,timeswNan)=betaReshape;
        beta=betaAll;
        pred=Xiter*beta;
        sse(j,:)=(sum((yiter-pred).^2,'omitnan')); 
    else
        pred=Xiter*beta;
        sse(j,:)=(sum((yiter-pred).^2));
    end
    predOut=NaN(size(Y));
    predOut(subsetiter,:)=pred;
end

    function [R,flag]=cholWrap(X,maxAttempts)
        attempts=0;
        [R,flag]=chol(X);
        
        while attempts<maxAttempts && flag~=0
            l=abs(eig(X));
            X=X+min(l)+eps;
            
            [R,flag]=chol(X);
            attempts=attempts+1;
        end
        
%         if flag~=0
%             error('Non-positive definite input not fixed in maximum number of attempts');
%         end
        
    end
    
end

%% QR factorization method
% Does not work well with NaNs and slower than Cholesky so no longer used.
%
%     [Q,R]=qr(Xiter,0);
%     Qty=Q'*yiter;
%     nsubset=nnz(subsetiter);
%     mse=(sum(yiter.^2)-sum(Qty.^2,1))./((nsubset-p)).*p;
%
%     betaHat=R\Qty;
%     RtR=R'*R;
%     F(j,:)=sum((betaHat'*RtR).*betaHat',2)./mse';
%F=F./p;